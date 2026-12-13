"""Miami plot generator for comparing two GWAS datasets.

Provides visualization of GWAS comparisons with mirrored y-axes:
- Top panel shows -log10(p) ascending (standard Manhattan)
- Bottom panel shows -log10(p) descending (inverted y-axis)
- Both panels share x-axis with consistent chromosome alignment
"""

from typing import Any, List, Optional, Tuple, Union

from ._figure import render_figure
from ._plotter_utils import (
    DEFAULT_GENOMEWIDE_THRESHOLD,
    UNSET,
    ThresholdArg,
    resolve_threshold,
)
from .backends import BackendType, get_backend
from .backends.hover import HoverConfig
from .config import GenomeWideConfig, GenomeWideStyle
from .exceptions import ValidationError
from .manhattan import prepare_genomewide_frames
from .panels.miami import MiamiRequest, miami_plan
from .schemas import Canonical
from .species import Species, resolve_species
from .utils import DataFrameLike, to_pandas


class MiamiPlotter:
    """Miami plot generator for comparing two GWAS datasets.

    Creates mirrored Manhattan plots with top panel showing -log10(p)
    ascending and bottom panel showing -log10(p) descending, enabling
    visual comparison of two GWAS results.

    Supports multiple rendering backends:
    - matplotlib (default): Static publication-quality plots
    - plotly: Interactive HTML with hover tooltips
    - bokeh: Interactive HTML for dashboards

    Args:
        species: Species name, alias or record ('canine', 'dog', 'feline',
            'human', or None). An unknown name raises ValidationError.
            Used to determine chromosome order.
        backend: Plotting backend ('matplotlib', 'plotly', or 'bokeh').
        genomewide_threshold: P-value threshold for significance line.

    Example:
        >>> plotter = MiamiPlotter(species="human")
        >>> fig = plotter.plot_miami(discovery_df, replication_df)
        >>> fig.savefig("miami_plot.png", dpi=150)
    """

    def __init__(
        self,
        species: str | Species | None = "canine",
        backend: BackendType = "matplotlib",
        genomewide_threshold: float = DEFAULT_GENOMEWIDE_THRESHOLD,
    ):
        """Initialize the Miami plotter."""
        self.species = resolve_species(species)
        self._backend = get_backend(backend)
        self.genomewide_threshold = genomewide_threshold

    def plot_miami(
        self,
        top_df: DataFrameLike,
        bottom_df: DataFrameLike,
        *,
        config: GenomeWideConfig = GenomeWideConfig(),
        rs_col: Optional[str] = None,
        top_threshold: ThresholdArg = UNSET,
        bottom_threshold: ThresholdArg = UNSET,
        top_label: Optional[str] = None,
        bottom_label: Optional[str] = None,
        top_snp_annotations: Optional[List[str]] = None,
        bottom_snp_annotations: Optional[List[str]] = None,
        highlight_regions: Optional[List[Tuple[Union[int, str], int, int]]] = None,
        highlight_color: str = "yellow",
        highlight_alpha: float = 0.3,
        figsize: Tuple[float, float] = (12, 8),
        title: Optional[str] = None,
        style: GenomeWideStyle = GenomeWideStyle(),
    ) -> Any:
        """Create a Miami plot comparing two GWAS datasets.

        The top panel displays -log10(p) values ascending (standard Manhattan),
        while the bottom panel displays -log10(p) descending (inverted), creating
        a mirrored comparison.

        Args:
            top_df: GWAS results DataFrame for top panel.
            bottom_df: GWAS results DataFrame for bottom panel.
            config: Column names and chromosome order. Both panels are
                validated against it and laid out on its chromosome order.
            rs_col: Column name for SNP RS ID (for hover tooltips and annotations).
            top_threshold: Significance threshold for the top panel. Defaults to
                the plotter's ``genomewide_threshold``; pass None to draw no line.
            bottom_threshold: Significance threshold for the bottom panel. Same
                defaulting as ``top_threshold``.
            top_label: Label for top panel (e.g., "Discovery").
            bottom_label: Label for bottom panel (e.g., "Replication").
            top_snp_annotations: List of SNP IDs to annotate on top panel.
                Requires rs_col to be set. Basic text labels (no collision avoidance).
            bottom_snp_annotations: List of SNP IDs to annotate on bottom panel.
                Requires rs_col to be set. Basic text labels (no collision avoidance).
            highlight_regions: List of (chrom, start, end) tuples to highlight,
                in 1-based positions with ``1 <= start <= end``. The chromosome
                may be an integer or carry a "chr" prefix. Regions are drawn as
                vertical spans across both panels. A span stops at the last
                plotted position of its chromosome; a region on a chromosome
                with no data, or starting past its last plotted position, is
                skipped with a ``UserWarning``.
            highlight_color: Color for highlighted regions.
            highlight_alpha: Transparency for highlighted regions (0-1).
            figsize: Figure size as (width, height).
            title: Overall plot title.
            style: Palette, points, fonts and chromosome axis of both panels.

        Returns:
            Figure object (type depends on backend).

        Raises:
            ValidationError: If either frame is empty or lacks a configured
                column, or ``rs_col`` when given, or if the plotter's species
                has no chromosome order and ``config.custom_chrom_order`` is
                not set, if a highlight region starts before position 1 or
                after its own end, or if a threshold is outside (0, 1].

        Example:
            >>> fig = plotter.plot_miami(
            ...     discovery_df,
            ...     replication_df,
            ...     top_label="Discovery",
            ...     bottom_label="Replication",
            ... )
        """
        for chrom, start, end in highlight_regions or ():
            if start < 1:
                raise ValidationError(
                    f"highlight_regions entry ({chrom!r}, {start}, {end}): "
                    "start must be >= 1"
                )
            if start > end:
                raise ValidationError(
                    f"highlight_regions entry ({chrom!r}, {start}, {end}): "
                    "start must not exceed end"
                )
        top_df, bottom_df = to_pandas(top_df), to_pandas(bottom_df)
        top_threshold = resolve_threshold(
            top_threshold, self.genomewide_threshold, parameter="top_threshold"
        )
        bottom_threshold = resolve_threshold(
            bottom_threshold, self.genomewide_threshold, parameter="bottom_threshold"
        )

        top_prepared, bottom_prepared = prepare_genomewide_frames(
            [top_df, bottom_df],
            config,
            species=self.species,
            rs_col=rs_col,
            style=style,
        )

        request = MiamiRequest(
            top=top_prepared,
            bottom=bottom_prepared,
            hover=(
                HoverConfig(
                    snp_col=Canonical.RS, pos_col=Canonical.POS, p_col=Canonical.P
                )
                if rs_col is not None
                else None
            ),
            rs_col=Canonical.RS if rs_col is not None else None,
            top_threshold=top_threshold,
            bottom_threshold=bottom_threshold,
            top_label=top_label,
            bottom_label=bottom_label,
            top_annotations=tuple(top_snp_annotations or ()),
            bottom_annotations=tuple(bottom_snp_annotations or ()),
            highlights=tuple(highlight_regions or ()),
            highlight_color=highlight_color,
            highlight_alpha=highlight_alpha,
            figsize=figsize,
            title=title,
            style=style,
        )
        return render_figure(self._backend, miami_plan(request))
