"""Pydantic configuration classes for pyLocusZoom plot methods.

Each option a plot method accepts is declared once, on the model that owns
it, and the method takes the model as a value. Every model is immutable
(frozen), so one built in a notebook can be handed to as many calls as
needed.

Example:
    >>> from pylocuszoom import DisplayConfig, LDConfig, LocusZoomPlotter
    >>> plotter = LocusZoomPlotter(species="canine")
    >>> fig = plotter.plot(
    ...     gwas_df,
    ...     chrom=1,
    ...     start=1000000,
    ...     end=2000000,
    ...     ld=LDConfig(lead_pos=1500000, ld_col="R2"),
    ...     display=DisplayConfig(snp_labels=False),
    ... )
"""

import os
from typing import (
    Annotated,
    Any,
    List,
    Literal,
    Optional,
    Tuple,
    Union,
)

import matplotlib.colors as mcolors
import pandas as pd
import pydantic
from pydantic import (
    BaseModel,
    BeforeValidator,
    ConfigDict,
    Field,
    ValidationInfo,
    field_validator,
    model_validator,
)

from ._data import validate_threshold
from ._ld_matrix import ordered_snp_ids
from ._liftover import CoordinateLifter, load_chain
from ._plotter_utils import (
    CHROMOSOME_GAP,
    DEFAULT_EQTL_THRESHOLD,
)
from .exceptions import ValidationError
from .ld import LDMetric
from .schemas import Canonical
from .utils import normalize_chrom, to_pandas

PValueThreshold = Annotated[
    float, Field(gt=0, le=1), BeforeValidator(validate_threshold)
]


def _describe(error: pydantic.ValidationError) -> str:
    """Name each failing field and why, without pydantic's type codes and URLs."""
    faults = []
    for fault in error.errors():
        field = ".".join(str(part) for part in fault["loc"])
        message = fault["msg"].removeprefix("Value error, ")
        faults.append(f"{field}: {message}" if field else message)
    return f"Invalid {error.title}: " + "; ".join(faults)


class _Config(BaseModel):
    """Base of every config model: a rejected value raises our ValidationError.

    pydantic's own ``ValidationError`` shares the name but not the hierarchy,
    so ``except PyLocusZoomError`` would miss it. An unknown field is an
    error too, so a misspelt or removed option cannot be silently dropped.
    Every float field rejects infinity and NaN, so a field needs no marker of
    its own. Subclasses' ``model_config`` merges with this one.
    """

    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)

    def __init__(self, /, **data: Any) -> None:
        try:
            super().__init__(**data)
        except pydantic.ValidationError as error:
            raise ValidationError(_describe(error)) from error

    def __setattr__(self, name: str, value: Any) -> None:
        try:
            super().__setattr__(name, value)
        except pydantic.ValidationError as error:
            raise ValidationError(_describe(error)) from error


class RegionConfig(_Config):
    """Genomic region specification.

    Attributes:
        chrom: Chromosome number or name (e.g., 1, "A1", "X").
        start: Start position in base pairs (1-based, must be >= 1).
        end: End position in base pairs (must be > start).
    """

    model_config = ConfigDict(frozen=True)

    chrom: Union[int, str]
    start: int = Field(..., ge=1)
    end: int = Field(..., gt=0)

    @field_validator("chrom")
    @classmethod
    def validate_chrom(cls, v: Union[int, str]) -> Union[int, str]:
        """Validate chromosome: int must be >= 1, string must be non-empty."""
        if isinstance(v, int) and v < 1:
            raise ValidationError(f"Integer chromosome must be >= 1, got {v}")
        if isinstance(v, str) and not v.strip():
            raise ValidationError("Chromosome string must not be empty")
        return v

    @model_validator(mode="after")
    def validate_region(self) -> "RegionConfig":
        """Validate that start < end."""
        if self.start >= self.end:
            raise ValidationError(f"start ({self.start}) must be < end ({self.end})")
        return self


class ColumnConfig(_Config):
    """DataFrame column name mappings for GWAS data.

    The defaults are the canonical names every loader emits, so a loaded
    frame needs no config at all.

    Attributes:
        chrom_col: Column name for chromosome. A frame without it raises;
            None selects the region by position only, for a frame already
            scoped to the region's chromosome.
        pos_col: Column name for genomic position.
        p_col: Column name for p-value.
        rs_col: Column name for SNP identifier.
    """

    model_config = ConfigDict(frozen=True)

    chrom_col: Optional[str] = Canonical.CHROM
    pos_col: str = Canonical.POS
    p_col: str = Canonical.P
    rs_col: str = Canonical.RS


class DisplayConfig(_Config):
    """Display and visual options for plots.

    Attributes:
        snp_labels: Whether to show SNP labels on plot.
        label_top_n: Number of top SNPs to label per association panel.
            None takes the method's default: 5 on ``plot()``, 3 on
            ``plot_stacked()``, whose panels are shorter.
        show_recombination: Whether to show recombination rate overlay.
        auto_genes: Fetch the gene track when no ``genes_df`` is supplied.
            None inherits the plotter's constructor setting.
        figsize: Figure size as (width, height) in inches.
    """

    model_config = ConfigDict(frozen=True)

    snp_labels: bool = True
    label_top_n: Optional[int] = Field(default=None, ge=0)
    show_recombination: bool = True
    auto_genes: Optional[bool] = None
    figsize: Tuple[float, float] = (12.0, 8.0)

    def with_defaults(self, *, label_top_n: int, auto_genes: bool) -> "DisplayConfig":
        """Return a copy with the unset fields filled from the caller's defaults.

        Args:
            label_top_n: The plot method's own label count.
            auto_genes: The plotter's constructor setting.
        """
        return self.model_copy(
            update={
                "label_top_n": (
                    label_top_n if self.label_top_n is None else self.label_top_n
                ),
                "auto_genes": auto_genes
                if self.auto_genes is None
                else self.auto_genes,
            }
        )


class LDConfig(_Config):
    """Linkage disequilibrium configuration.

    Supports three modes:
    1. No LD coloring: All fields None (default)
    2. Pre-computed LD: Provide ld_col for column with R^2 values
    3. Calculate LD: Provide lead_pos and ld_reference_file

    Attributes:
        lead_pos: Position of lead/index SNP to highlight.
        ld_reference_file: Path to PLINK binary fileset for LD calculation.
        ld_col: Column name for pre-computed LD (R^2) values.
    """

    model_config = ConfigDict(frozen=True)

    lead_pos: Optional[int] = Field(default=None, ge=1)
    ld_reference_file: Optional[str] = None
    ld_col: Optional[str] = None

    @model_validator(mode="after")
    def validate_ld_config(self) -> "LDConfig":
        """Validate LD configuration is not contradictory.

        ld_col means LD is pre-computed in a DataFrame column.
        ld_reference_file means LD should be calculated from a PLINK fileset.
        These are mutually exclusive -- using both is ambiguous.
        """
        if self.ld_col is not None and self.ld_reference_file is not None:
            raise ValidationError(
                "Cannot specify both ld_col (pre-computed LD) and "
                "ld_reference_file (compute LD). Choose one."
            )
        return self


class LiftoverConfig(_Config):
    """Plot summary statistics from one genome build on another build's annotations.

    With a ``lifter`` or a ``chain_path``, ``plot()`` treats ``gwas_df``,
    ``start``, ``end`` and ``ld.lead_pos`` as source-build coordinates and
    lifts the region's SNPs to the plotter's ``genome_build`` before drawing.
    Gene, exon, eQTL and fine-mapping frames are taken as already in the
    target build. The default, neither set, plots without liftover.

    Attributes:
        lifter: Coordinate lifter exposing pyliftover's ``convert_coordinate``,
            such as a ``pyliftover.LiftOver``.
        chain_path: UCSC chain file from the source build to the plotter's
            build, loaded with pyliftover. Loaded chains are cached per path.
        lift_recombination: Lift the recombination maps the plotter loads,
            managed or from ``recomb_data_dir``, through the same chain rather
            than the registered one. The maps must be in the chain's source
            build. A ``PanelInputs.recomb_df`` is never lifted.
    """

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    lifter: Optional[CoordinateLifter] = None
    chain_path: Optional[Union[str, os.PathLike]] = None
    lift_recombination: bool = False

    @model_validator(mode="after")
    def validate_one_source(self) -> "LiftoverConfig":
        """Validate that at most one lifter source is named, and one is if needed."""
        if self.lifter is not None and self.chain_path is not None:
            raise ValidationError("Pass either lifter or chain_path, not both")
        if self.lift_recombination and self.lifter is None and self.chain_path is None:
            raise ValidationError("lift_recombination requires a lifter or chain_path")
        return self

    def resolve(self) -> Optional[CoordinateLifter]:
        """Return the lifter to use, loading ``chain_path`` if needed, or None."""
        if self.chain_path is not None:
            # load_chain caches by path, and a PathLike need not be hashable.
            return load_chain(os.fspath(self.chain_path))
        return self.lifter


def _collect_frame(value: Any) -> Any:
    """Collect a Spark frame to pandas, as every plot method does its own."""
    if value is None or isinstance(value, pd.DataFrame):
        return value
    return to_pandas(value)


# A pandas DataFrame field that also accepts a PySpark frame.
Frame = Annotated[pd.DataFrame, BeforeValidator(_collect_frame)]


class EqtlInput(_Config):
    """The eQTL panel: its frame and how to filter and threshold it.

    Attributes:
        data: eQTL results with ``pos`` and ``p_value`` columns, plus
            ``gene`` to filter on and optionally ``effect_size``.
        gene: Gene to keep, matched exactly against the ``gene`` column.
            None keeps every row.
        threshold: P-value of the eQTL significance line, in (0, 1].
        chrom_col: Chromosome column; None selects the region by position
            only, for a frame already scoped to the region's chromosome.
    """

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    data: Frame
    gene: Optional[str] = None
    threshold: PValueThreshold = DEFAULT_EQTL_THRESHOLD
    chrom_col: Optional[str] = Canonical.CHROM


class FinemappingInput(_Config):
    """The fine-mapping panel: its frame and credible-set column.

    Attributes:
        data: Fine-mapping results with ``pos`` and ``pip`` columns.
        cs_col: Credible-set column. The default ``"cs"`` may be absent,
            which draws PIPs without credible sets; any other name must be
            a column of ``data``. None draws no credible sets.
        chrom_col: Chromosome column; None selects the region by position
            only, for a frame already scoped to the region's chromosome.
    """

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    data: Frame
    cs_col: Optional[str] = "cs"
    chrom_col: Optional[str] = Canonical.CHROM


class LDHeatmapInput(_Config):
    """The LD heatmap drawn under the association panel.

    Attributes:
        matrix: Square pairwise LD matrix.
        snp_ids: Unique SNP IDs in row order, consistent with any matrix
            labels. Matched against the association frame's ``rs_col``.
        height: Heatmap height as a fraction of the association panel's.
        metric: ``"r2"`` or ``"dprime"``, the colour-bar label.
    """

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    matrix: Frame
    snp_ids: Annotated[List[str], BeforeValidator(ordered_snp_ids)]
    height: float = Field(default=0.25, gt=0)
    metric: LDMetric = "r2"


class PanelInputs(_Config):
    """Caller-supplied data for the optional panels beneath the association track.

    Each optional panel is one model, so an option cannot be given without
    the frame it applies to. Every frame accepts a PySpark DataFrame, which
    is collected to pandas.

    Attributes:
        genes_df: Gene annotations with ``chr``, ``start``, ``end`` and
            ``gene_name`` columns.
        exons_df: Exon annotations with the same columns. Supply matching
            ``gene_id`` values in both frames to disambiguate overlapping genes.
        recomb_df: Recombination map rows for the region's chromosome,
            replacing the plotter's own maps. Pass the whole map, or at least
            the row at or before the region's start and the row at or after
            its end; the overlay clips the map to the region.
        eqtl: The eQTL panel.
        finemapping: The fine-mapping panel.
        ld_heatmap: The LD heatmap panel.
    """

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    genes_df: Optional[Frame] = None
    exons_df: Optional[Frame] = None
    recomb_df: Optional[Frame] = None
    eqtl: Optional[EqtlInput] = None
    finemapping: Optional[FinemappingInput] = None
    ld_heatmap: Optional[LDHeatmapInput] = None


def _require_lead(ld: LDConfig, where: str) -> None:
    """Reject LD computed from a fileset with no lead to compute it against."""
    if ld.ld_reference_file is not None and ld.lead_pos is None:
        raise ValidationError(
            f"{where}computing LD from ld_reference_file needs a lead position"
        )


def _require_lead_in_region(ld: LDConfig, region: RegionConfig, where: str) -> None:
    """Reject a lead the plot would draw off its own axis."""
    if ld.lead_pos is not None and not region.start <= ld.lead_pos <= region.end:
        raise ValidationError(
            f"{where}lead_pos {ld.lead_pos} is outside the region "
            f"chr{region.chrom}:{region.start}-{region.end}"
        )


class PlotConfig(_Config):
    """Everything ``plot()`` was asked for, as one validated value.

    ``plot()`` builds one from its arguments; the cross-model rules live
    here. Callers do not construct it.

    Attributes:
        region: Genomic region specification (required).
        columns: DataFrame column name mappings.
        display: Display and visual options.
        ld: Linkage disequilibrium configuration.
        panels: Data for the optional panels beneath the association track.
    """

    model_config = ConfigDict(frozen=True)

    region: RegionConfig
    columns: ColumnConfig = Field(default_factory=ColumnConfig)
    display: DisplayConfig = Field(default_factory=DisplayConfig)
    ld: LDConfig = Field(default_factory=LDConfig)
    panels: PanelInputs = Field(default_factory=PanelInputs)

    def panel_lds(self) -> List[LDConfig]:
        """Return the LD options of each association panel, top to bottom."""
        return [self.ld]

    @model_validator(mode="after")
    def validate_panel_leads(self) -> "PlotConfig":
        """Validate that every panel computing LD from a fileset has a lead,
        and that every lead lies inside the region."""
        lds = self.panel_lds()
        for index, ld in enumerate(lds):
            where = f"panel {index + 1}: " if len(lds) > 1 else ""
            _require_lead(ld, where)
            _require_lead_in_region(ld, self.region, where)
        return self


class StackedPlotConfig(PlotConfig):
    """Everything ``plot_stacked()`` was asked for, as one validated value.

    Extends :class:`PlotConfig` with the per-panel lists, each of which must
    hold one entry per GWAS frame. A list entry replaces the broadcast
    ``ld`` value for its panel.

    Attributes:
        n_panels: Number of association panels, one per GWAS frame.
        lead_positions: List of lead SNP positions (one per panel).
        panel_labels: List of panel labels (one per panel).
        ld_reference_files: List of PLINK filesets (one per panel).
    """

    n_panels: int = Field(..., ge=1)
    lead_positions: Optional[List[Annotated[int, Field(ge=1)]]] = None
    panel_labels: Optional[List[str]] = None
    ld_reference_files: Optional[List[str]] = None

    @field_validator("lead_positions", "panel_labels", "ld_reference_files")
    @classmethod
    def validate_one_entry_per_panel(
        cls, value: Optional[list], info: ValidationInfo
    ) -> Optional[list]:
        """Validate that a per-panel list has one entry per panel."""
        n_panels = info.data.get("n_panels")
        if value is not None and n_panels is not None and len(value) != n_panels:
            raise ValidationError(
                f"{info.field_name} length ({len(value)}) must match "
                f"number of GWAS DataFrames ({n_panels})"
            )
        return value

    def panel_lds(self) -> List[LDConfig]:
        """Resolve each panel's LD options from the broadcast and the lists."""
        return [
            LDConfig(
                lead_pos=self.ld.lead_pos
                if self.lead_positions is None
                else self.lead_positions[index],
                ld_reference_file=self.ld.ld_reference_file
                if self.ld_reference_files is None
                else self.ld_reference_files[index],
                ld_col=self.ld.ld_col,
            )
            for index in range(self.n_panels)
        ]


class GenomeWideConfig(_Config):
    """Column names and chromosome order for the genome-wide plot families.

    Manhattan, QQ and Miami plots lay a whole-genome frame out along one
    chromosome axis, so they share one column contract. ``plot_qq`` reads
    only ``p_col`` and ``weight_col``.

    Attributes:
        chrom_col: Column name for chromosome.
        pos_col: Column name for genomic position.
        p_col: Column name for p-value.
        custom_chrom_order: Chromosome order along the axis, overriding the
            plotter's species order. Each chromosome is listed once; a leading
            ``chr`` is ignored, so ``"1"`` and ``"chr1"`` are the same name.
        weight_col: Column holding the number of tests each row stands for,
            for a frame that is a sample of a larger scan. Set it to the
            inverse of the row's inclusion probability: 1 for a row kept
            outright, ``1 / f`` for a row kept at random with probability
            ``f``. QQ panels and their lambda then describe the whole scan;
            Manhattan panels draw each row once whatever its weight. Every
            method that lays out chromosomes requires the column and checks
            that each weight is a positive, finite number. None treats each
            row as one test.
    """

    model_config = ConfigDict(frozen=True)

    chrom_col: str = Canonical.CHROM
    pos_col: str = Canonical.POS
    p_col: str = Canonical.P
    custom_chrom_order: Optional[List[str]] = None
    weight_col: Optional[str] = None

    @field_validator("custom_chrom_order")
    @classmethod
    def validate_custom_chrom_order(cls, v: Optional[List[str]]) -> Optional[List[str]]:
        """Reject an order that names a chromosome twice once 'chr' is removed."""
        if v is None:
            return v
        names = [normalize_chrom(chrom) for chrom in v]
        repeated = [name for name in dict.fromkeys(names) if names.count(name) > 1]
        if repeated:
            raise ValidationError(
                "each chromosome may be listed once (a leading 'chr' is "
                "ignored), but these are listed more than once: "
                + ", ".join(repr(name) for name in repeated)
            )
        return v


PositiveFontSize = Annotated[int, Field(gt=0)]


class GenomeWideStyle(_Config):
    """Colours, points, fonts and chromosome axis of the genome-wide plots.

    Every Manhattan, QQ, Manhattan-QQ, stacked and Miami method takes one as
    ``style``. The default reproduces each method's own look, so a field left
    unset changes nothing. A field whose default is None takes the method's
    own value, which differs by method: the chromosome ticks
    are 8 pt on a genomic axis and 10 pt on a category axis, the points of a
    categorical Manhattan are larger, and a stacked figure uses smaller panel
    titles and axis labels.

    Attributes:
        palette: Colours cycled over the chromosomes in display order, or
            over the categories of a categorical Manhattan. Any matplotlib
            colour spec; each is stored as a hex string, which every backend
            accepts. To use a matplotlib colormap, pass its ``colors``. None
            keeps the default glasbey palette.
        point_size: Marker area in matplotlib's ``s`` units, applied to the
            Manhattan and QQ points. The interactive backends convert it to
            a diameter. None keeps the method's size.
        point_alpha: Marker opacity in (0, 1] for Manhattan and QQ points.
            None draws them opaque.
        title_fontsize: Size of the figure title that ``title`` sets on a
            multi-panel figure (Manhattan-QQ, stacked, Miami).
        panel_title_fontsize: Size of the title drawn on each panel: the QQ
            lambda titles, the ``title`` of a single-panel
            ``plot_manhattan`` or ``plot_qq``, and stacked panel labels drawn
            ``"above"``.
        axis_label_fontsize: Size of the x and y axis labels.
        tick_label_fontsize: Size of the tick labels on both axes.
        tick_step: Label every ``tick_step``-th chromosome (or category) that
            carries data, starting with the first. At least 1.
        tick_rotation: Rotation of the chromosome or category tick labels in
            degrees. None keeps the method's rotation.
        chrom_gap: Gap in base pairs between one chromosome's last position
            and the next chromosome's first on a genomic axis.
        line_style: Matplotlib linestyle of the significance and suggestive
            lines and the QQ diagonal: ``"-"``, ``"--"``, ``":"`` or ``"-."``.
        line_width: Width of the same lines.
        title_fontweight: Weight of the figure title and the panel titles,
            ``"bold"`` or ``"normal"``.
        point_edge_width: Outline width of the Manhattan and QQ points; 0
            draws no outline. None keeps the method's width.
        y_headroom: Space left above the highest Manhattan point or threshold
            line, as a fraction of its height. A Manhattan panel and the QQ
            panel beside it, and the two Miami halves, share one limit
            padded from the higher of the two.
        manhattan_qq_width_ratio: Width of the Manhattan panel relative to the
            QQ panel in a Manhattan-QQ figure.
        show_threshold_legend: Whether each Manhattan panel carries a key to
            its significance and suggestive lines, one ``P = 5e-08`` entry
            per line drawn. A panel that draws no line has no key.
        panel_label_position: Where ``plot_manhattan_stacked`` and
            ``plot_manhattan_qq_stacked`` draw each ``panel_labels`` entry.
            ``"inside"`` writes it in the top-left corner of its Manhattan
            panel at 10 pt. ``"above"`` makes it the panel's title, sized by
            ``panel_title_fontsize`` (10 pt when unset), widens the gap
            between rows so no title meets the tick labels of the row above,
            and moves the ``title`` of ``plot_manhattan_stacked`` from the
            top panel to the figure. Plotly keeps its fixed row spacing, which
            leaves no room above the rows of ``plot_manhattan_stacked``. Miami
            labels stay inside.
    """

    model_config = ConfigDict(frozen=True)

    palette: Optional[Tuple[str, ...]] = None
    point_size: Optional[float] = Field(default=None, gt=0)
    point_alpha: Optional[float] = Field(default=None, gt=0, le=1)
    title_fontsize: PositiveFontSize = 14
    panel_title_fontsize: Optional[PositiveFontSize] = None
    axis_label_fontsize: Optional[PositiveFontSize] = None
    tick_label_fontsize: Optional[PositiveFontSize] = None
    tick_step: int = Field(default=1, ge=1)
    tick_rotation: Optional[int] = None
    chrom_gap: int = Field(default=CHROMOSOME_GAP, ge=0)
    line_style: Literal["-", "--", ":", "-."] = "--"
    line_width: float = Field(default=1.0, gt=0)
    title_fontweight: Literal["bold", "normal"] = "bold"
    point_edge_width: Optional[float] = Field(default=None, ge=0)
    y_headroom: float = Field(default=0.1, ge=0)
    manhattan_qq_width_ratio: float = Field(default=2.5, gt=0)
    show_threshold_legend: bool = True
    panel_label_position: Literal["inside", "above"] = "inside"

    @field_validator("palette", mode="before")
    @classmethod
    def validate_palette(cls, v: Any) -> Any:
        """Validate a non-empty sequence of colours and store each as hex."""
        if v is None:
            return v
        if isinstance(v, str):
            raise ValidationError(
                "palette must be a sequence of colours, not one string"
            )
        colours = list(v)
        if not colours:
            raise ValidationError("palette must name at least one colour")
        for colour in colours:
            if not mcolors.is_color_like(colour):
                raise ValidationError(f"palette entry {colour!r} is not a colour")
        return tuple(mcolors.to_hex(colour) for colour in colours)


class ColocConfig(_Config):
    """Configuration for colocalization plot.

    Attributes:
        gwas_p_col: Column name for GWAS p-values.
        eqtl_p_col: Column name for eQTL p-values.
        chrom_col: Shared chromosome column, or None for a single-chromosome pair.
        pos_col: Column name for genomic position.
        rs_col: Optional column name for SNP identifiers.
        ld_col: Optional column name for pre-computed LD values.
        lead_snp: Optional lead SNP identifier for highlighting.
        show_correlation: Whether to display Pearson correlation.
        color_by_effect: Whether to color by effect direction agreement.
        gwas_effect_col: Column name for GWAS effect sizes.
        eqtl_effect_col: Column name for eQTL effect sizes.
        h4_posterior: Optional COLOC H4 posterior probability to display.
        figsize: Figure size as (width, height).
    """

    model_config = ConfigDict(frozen=True)

    gwas_p_col: str = "p_gwas"
    eqtl_p_col: str = "p_eqtl"
    chrom_col: Optional[str] = Canonical.CHROM
    pos_col: str = Canonical.POS
    rs_col: Optional[str] = Canonical.RS
    ld_col: Optional[str] = None
    lead_snp: Optional[str] = None
    show_correlation: bool = True
    color_by_effect: bool = False
    gwas_effect_col: Optional[str] = None
    eqtl_effect_col: Optional[str] = None
    h4_posterior: Optional[float] = Field(default=None, ge=0, le=1)
    figsize: Tuple[float, float] = (8.0, 8.0)

    @model_validator(mode="after")
    def validate_effect_coloring(self) -> "ColocConfig":
        """Validate that effect coloring has required columns."""
        if self.color_by_effect:
            if self.gwas_effect_col is None or self.eqtl_effect_col is None:
                raise ValidationError(
                    "color_by_effect=True requires gwas_effect_col and eqtl_effect_col"
                )
        return self


__all__ = [
    "RegionConfig",
    "ColumnConfig",
    "DisplayConfig",
    "LDConfig",
    "LiftoverConfig",
    "EqtlInput",
    "FinemappingInput",
    "LDHeatmapInput",
    "PanelInputs",
    "PlotConfig",
    "StackedPlotConfig",
    "GenomeWideConfig",
    "GenomeWideStyle",
    "ColocConfig",
]
