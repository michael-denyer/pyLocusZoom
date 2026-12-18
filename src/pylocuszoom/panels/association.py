"""The association panel: the scatter every regional figure is built around."""

from dataclasses import dataclass, field
from typing import Any, Optional, cast

import pandas as pd

from .._data import prepare_pvalue_data
from .._label_data import select_label_candidates
from .._liftover import LiftedPanel
from ..backends.base import (
    PlotBackend,
    SupportsSNPLabels,
)
from ..backends.composition import (
    LD_LEGEND_TITLE,
    ld_legend_entries,
    render_recombination_overlay,
)
from ..backends.hover import HoverConfig, HoverDataBuilder
from ..colors import (
    LEAD_SNP_COLOR,
    NO_DATA_COLOR,
    get_ld_bin,
    get_ld_color_palette,
)
from ..config import ColumnConfig, DisplayConfig, LDConfig, RegionConfig
from ..exceptions import ValidationError
from ..schemas import Canonical, gwas_plot_spec
from ..utils import filter_by_region
from ..validation import check, resolve_column
from ._shared import (
    REGIONAL_LINE_ALPHA,
    add_significance_line,
    set_regional_pvalue_ylim,
)


@dataclass(frozen=True, eq=False)
class AssociationSource:
    """A panel's in-region source rows and options, before optional liftover."""

    data: pd.DataFrame
    ld: LDConfig
    label: Optional[str]

    @classmethod
    def select(
        cls,
        frame: pd.DataFrame,
        region: RegionConfig,
        columns: ColumnConfig,
        ld: LDConfig,
        label: Optional[str],
    ) -> "AssociationSource":
        """Select once, then give each role its own column and each row a local key."""
        check(frame, gwas_plot_spec(columns.pos_col, columns.p_col))
        ld_col = resolve_column(frame, ld.ld_col, parameter="ld_col")
        rs_col = resolve_column(
            frame, columns.rs_col, parameter="rs_col", optional_default=Canonical.RS
        )
        if ld.ld_reference_file is not None and rs_col is None:
            raise ValidationError(
                "ld_reference_file needs SNP ids to compute LD, and column "
                f"'{columns.rs_col}' is not in the GWAS data. Add it, or name "
                "the SNP id column with ColumnConfig(rs_col=...)."
            )
        selected = filter_by_region(
            frame,
            region=(region.chrom, region.start, region.end),
            chrom_col=columns.chrom_col,
            pos_col=columns.pos_col,
        )
        roles = {
            Canonical.POS: selected[columns.pos_col],
            Canonical.P: selected[columns.p_col],
        }
        if rs_col is not None:
            roles[Canonical.RS] = selected[rs_col]
        if ld_col is not None:
            roles["R2"] = selected[ld_col]
        return cls(pd.DataFrame(roles).reset_index(drop=True), ld, label)

    def prepare(self, lifted: Optional[LiftedPanel] = None) -> "AssociationInput":
        """Rank surviving rows by raw p-value, preserving any source-lead restriction."""
        if lifted is None:
            frame = self.data
            rows = (
                frame.index[frame[Canonical.POS].eq(self.ld.lead_pos)]
                if self.ld.lead_pos is not None
                else None
            )
        else:
            frame = lifted.result.lifted_df
            rows = lifted.source_lead_rows
        data = prepare_pvalue_data(frame, Canonical.P, "regional")
        candidates = data if rows is None else data.loc[data.index.isin(rows)]
        lead_index = (
            int(candidates[Canonical.P].idxmin()) if not candidates.empty else None
        )
        return AssociationInput(data, lead_index, self.ld, self.label)


@dataclass(frozen=True, eq=False)
class AssociationInput:
    """One scored frame, with the same lead row for every panel consumer."""

    data: pd.DataFrame
    lead_index: Optional[int]
    ld: LDConfig
    label: Optional[str]
    ld_bins: Optional[pd.Series] = field(init=False, default=None, repr=False)

    def __post_init__(self) -> None:
        """Validate only surviving rows, including after reference LD is added."""
        if self.ld_col is not None:
            # Categorical.map also visits categories removed by region selection.
            bins = [get_ld_bin(value) for value in self.data[self.ld_col]]
            object.__setattr__(self, "ld_bins", pd.Series(bins, index=self.data.index))

    @property
    def rs_col(self) -> Optional[str]:
        """The internal SNP role, when the source supplied IDs."""
        return Canonical.RS if Canonical.RS in self.data else None

    @property
    def ld_col(self) -> Optional[str]:
        """The internal LD role, whether supplied or computed."""
        return "R2" if "R2" in self.data else None

    @property
    def lead_snp_id(self) -> Optional[str]:
        """ID of the selected variant, shared by LD calculation and the heatmap."""
        if self.lead_index is None or self.rs_col is None:
            return None
        value = self.data.at[self.lead_index, self.rs_col]
        if not pd.api.types.is_scalar(value):
            raise ValidationError("Expected one ID for the selected lead SNP")
        return None if pd.isna(value) else value


@dataclass(frozen=True)
class AssociationPanel:
    """One prepared association input and its presentation policy."""

    prepared: AssociationInput
    region: RegionConfig
    height: float
    display: DisplayConfig
    genomewide_threshold: Optional[float]
    recomb_df: Optional[pd.DataFrame]
    add_ld_legend: bool

    def draw(self, backend: PlotBackend, ax: Any) -> None:
        """Draw the association scatter with its axes, overlay, and legends."""
        prepared = self.prepared
        df = prepared.data
        start, end = self.region.start, self.region.end
        _draw_association_points(backend, ax, prepared)
        add_significance_line(
            backend, ax, self.genomewide_threshold, alpha=REGIONAL_LINE_ALPHA
        )
        backend.set_ylabel(ax, r"$-\log_{10}$ P")
        set_regional_pvalue_ylim(
            backend, ax, df["neglog10p"].max(), self.genomewide_threshold
        )
        backend.set_xlim(ax, start, end)

        # The plotter fills label_top_n through DisplayConfig.with_defaults.
        label_top_n = cast(int, self.display.label_top_n)
        if (
            self.display.snp_labels
            and prepared.rs_col is not None
            and label_top_n > 0
            and not df.empty
            and isinstance(backend, SupportsSNPLabels)
        ):
            backend.add_snp_labels(
                ax,
                select_label_candidates(
                    df,
                    pos_col=Canonical.POS,
                    lead_index=prepared.lead_index,
                    region_span=end - start,
                ),
                pos_col=Canonical.POS,
                neglog10p_col="neglog10p",
                rs_col=prepared.rs_col,
                label_top_n=label_top_n,
            )

        if self.recomb_df is not None and not self.recomb_df.empty:
            render_recombination_overlay(backend, ax, self.recomb_df, start, end)

        if prepared.label:
            backend.add_panel_label(ax, prepared.label)
        if self.add_ld_legend and prepared.ld_col is not None:
            backend.add_legend(ax, ld_legend_entries(), title=LD_LEGEND_TITLE)


def _draw_association_points(
    backend: PlotBackend, ax: Any, source: AssociationInput
) -> None:
    """Draw association points, including LD and lead-SNP styling."""
    df = source.data
    ld_col = source.ld_col
    hover_builder = HoverDataBuilder(
        HoverConfig(
            snp_col=source.rs_col,
            pos_col=Canonical.POS,
            p_col=Canonical.P,
            ld_col=ld_col,
        )
    )
    if source.ld_bins is not None:
        df = df.sort_values(ld_col, ascending=True, na_position="first")
        bins = source.ld_bins.loc[df.index]
        palette = get_ld_color_palette()
        groups = ((df[bins == label], palette[label]) for label in bins.unique())
    else:
        groups = [(df, NO_DATA_COLOR)]
    for points, color in groups:
        backend.scatter(
            ax,
            points[Canonical.POS],
            points["neglog10p"],
            colors=color,
            sizes=60,
            edgecolor="black",
            linewidth=0.5,
            zorder=2,
            hover_data=hover_builder.build(points),
        )

    if source.lead_index is not None:
        lead_snp = df.loc[[source.lead_index]]
        backend.scatter(
            ax,
            lead_snp[Canonical.POS],
            lead_snp["neglog10p"],
            colors=LEAD_SNP_COLOR,
            sizes=120,
            marker="D",
            edgecolor="black",
            linewidth=1.5,
            zorder=10,
            hover_data=hover_builder.build(lead_snp),
        )
