"""Manhattan and QQ plot generator.

Provides genome-wide visualization of GWAS results including:
- Manhattan plots (standard and categorical)
- QQ plots with confidence bands
- Combined Manhattan+QQ layouts
- Stacked multi-GWAS comparisons
"""

from typing import Any, List, Optional, Tuple

import pandas as pd

from ._data import validate_threshold
from ._figure import FigurePlan, render_figure
from ._plotter_utils import (
    DEFAULT_GENOMEWIDE_THRESHOLD,
    UNSET,
    ThresholdArg,
    resolve_threshold,
)
from .backends import BackendType, get_backend
from .config import GenomeWideConfig, GenomeWideStyle
from .exceptions import ValidationError
from .manhattan import prepare_categorical_data, prepare_genomewide_frames
from .panels._shared import MANHATTAN_CATEGORICAL_POINT_SIZE
from .panels.manhattan import (
    ManhattanPanelSpec,
    share_y_max,
    stacked_manhattan_specs,
)
from .panels.qq import QQPanelSpec, qq_title
from .qq import prepare_qq_data
from .schemas import Canonical
from .species import Species, resolve_species
from .utils import DataFrameLike, to_pandas


class ManhattanPlotter:
    """Manhattan and QQ plot generator for genome-wide visualizations.

    Creates publication-quality Manhattan plots, QQ plots, and combined
    layouts for GWAS summary statistics.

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

    Every method takes a :class:`~pylocuszoom.GenomeWideConfig` naming the
    chromosome, position and p-value columns and an optional chromosome
    order, and validates each frame against it before laying it out.

    Example:
        >>> plotter = ManhattanPlotter(species="human")
        >>> fig = plotter.plot_manhattan(gwas_df)
        >>> fig.savefig("manhattan.png", dpi=150)
        >>>
        >>> from pylocuszoom import GenomeWideConfig
        >>> columns = GenomeWideConfig(chrom_col="CHR", pos_col="BP", p_col="P")
        >>> fig = plotter.plot_manhattan(plink_df, config=columns)
    """

    def __init__(
        self,
        species: str | Species | None = "canine",
        backend: BackendType = "matplotlib",
        genomewide_threshold: float = DEFAULT_GENOMEWIDE_THRESHOLD,
    ):
        """Initialize the Manhattan plotter."""
        self.species = resolve_species(species)
        self._backend = get_backend(backend)
        self.genomewide_threshold = genomewide_threshold

    def plot_manhattan(
        self,
        df: DataFrameLike,
        *,
        config: GenomeWideConfig = GenomeWideConfig(),
        category_col: Optional[str] = None,
        category_order: Optional[List[str]] = None,
        significance_threshold: ThresholdArg = UNSET,
        figsize: Tuple[float, float] = (12, 5),
        title: Optional[str] = None,
        style: GenomeWideStyle = GenomeWideStyle(),
    ) -> Any:
        """Create a Manhattan plot.

        Shows associations across the genome with points colored by chromosome.
        Supports both standard Manhattan plots (genomic positions) and
        categorical Manhattan plots (PheWAS-style).

        Args:
            df: DataFrame with GWAS results.
            config: Column names and chromosome order. A categorical plot
                reads only ``config.p_col``.
            category_col: If provided, creates a categorical Manhattan plot
                (like PheWAS) using this column instead of genomic positions.
            category_order: Custom category order for categorical plots.
            significance_threshold: P-value threshold for the genome-wide
                significance line. Defaults to the plotter's
                ``genomewide_threshold``; pass None to draw no line.
            figsize: Figure size as (width, height).
            title: Plot title. Defaults to "Manhattan Plot".
            style: Palette, points, fonts and chromosome axis.

        Returns:
            Figure object (type depends on backend).

        Raises:
            ValidationError: If ``df`` is empty or lacks a configured column,
                or a threshold is outside (0, 1].

        Example:
            >>> # Standard Manhattan plot
            >>> fig = plotter.plot_manhattan(gwas_df)
            >>>
            >>> # Categorical Manhattan (PheWAS-style)
            >>> fig = plotter.plot_manhattan(
            ...     phewas_df,
            ...     category_col="phenotype_category",
            ...     config=GenomeWideConfig(p_col="pvalue"),
            ... )
        """
        df = to_pandas(df)
        significance_threshold = resolve_threshold(
            significance_threshold, self.genomewide_threshold
        )

        # Categorical Manhattan plot
        if category_col is not None:
            return self._plot_manhattan_categorical(
                df=df,
                category_col=category_col,
                p_col=config.p_col,
                category_order=category_order,
                significance_threshold=significance_threshold,
                figsize=figsize,
                title=title,
                style=style,
            )

        # Standard Manhattan plot
        prepared = prepare_genomewide_frames(
            [df], config, species=self.species, style=style
        )[0]

        panel = ManhattanPanelSpec(
            prepared,
            significance_threshold=significance_threshold,
            x_label="Chromosome",
            title=title or "Manhattan Plot",
            style=style,
        )
        return render_figure(self._backend, FigurePlan(panels=[panel], figsize=figsize))

    def _plot_manhattan_categorical(
        self,
        df: pd.DataFrame,
        category_col: str,
        p_col: str = Canonical.P,
        category_order: Optional[List[str]] = None,
        significance_threshold: Optional[float] = None,
        figsize: Tuple[float, float] = (12, 5),
        title: Optional[str] = None,
        style: GenomeWideStyle = GenomeWideStyle(),
    ) -> Any:
        """Create a categorical Manhattan plot (PheWAS-style).

        Internal method called by plot_manhattan when category_col is provided.
        """
        # Prepare data
        prepared = prepare_categorical_data(
            df=df,
            category_col=category_col,
            p_col=p_col,
            category_order=category_order,
            palette=style.palette,
        )
        panel = ManhattanPanelSpec(
            prepared,
            significance_threshold=significance_threshold,
            point_size=MANHATTAN_CATEGORICAL_POINT_SIZE,
            tick_fontsize=10,
            tick_rotation=45,
            tick_ha="right",
            x_label="Category",
            title=title or "Categorical Manhattan Plot",
            style=style,
        )
        return render_figure(self._backend, FigurePlan(panels=[panel], figsize=figsize))

    def plot_qq(
        self,
        df: DataFrameLike,
        *,
        config: GenomeWideConfig = GenomeWideConfig(),
        show_confidence_band: bool = True,
        show_lambda: bool = True,
        figsize: Tuple[float, float] = (6, 6),
        title: Optional[str] = None,
        style: GenomeWideStyle = GenomeWideStyle(),
    ) -> Any:
        """Create a QQ (quantile-quantile) plot.

        Shows observed vs expected -log10(p) distribution with optional
        95% confidence band and genomic inflation factor (lambda).

        Args:
            df: DataFrame with p-values.
            config: Column names; only ``config.p_col`` and
                ``config.weight_col`` are read.
            show_confidence_band: If True, show 95% confidence band.
            show_lambda: If True, show genomic inflation factor in title.
            figsize: Figure size as (width, height).
            title: Plot title. If None and show_lambda is True, shows lambda.
            style: Points and fonts; the palette and chromosome axis fields
                do not apply to a QQ panel.

        Returns:
            Figure object (type depends on backend).

        Example:
            >>> fig = plotter.plot_qq(gwas_df, config=GenomeWideConfig(p_col="pvalue"))
        """
        df = to_pandas(df)
        qq = prepare_qq_data(df, p_col=config.p_col, weight_col=config.weight_col)
        panel = QQPanelSpec(
            qq_df=qq.frame,
            show_confidence_band=show_confidence_band,
            title=title
            or qq_title(qq.lambda_gc, show_lambda=show_lambda, compact=False),
            title_fontsize=14,
            style=style,
        )
        return render_figure(self._backend, FigurePlan(panels=[panel], figsize=figsize))

    def plot_manhattan_stacked(
        self,
        gwas_dfs: List[DataFrameLike],
        *,
        config: GenomeWideConfig = GenomeWideConfig(),
        significance_threshold: ThresholdArg = UNSET,
        panel_labels: Optional[List[str]] = None,
        figsize: Tuple[float, float] = (12, 8),
        title: Optional[str] = None,
        style: GenomeWideStyle = GenomeWideStyle(),
    ) -> Any:
        """Create stacked Manhattan plots for multiple GWAS datasets.

        Vertically stacks multiple Manhattan plots for easy comparison across
        studies or phenotypes.

        Args:
            gwas_dfs: List of GWAS results DataFrames.
            config: Column names and chromosome order, shared by every frame.
            significance_threshold: P-value threshold for the genome-wide
                significance line. Defaults to the plotter's
                ``genomewide_threshold``; pass None to draw no line.
            panel_labels: Labels for each panel (one per DataFrame).
            figsize: Figure size as (width, height).
            title: Overall plot title.
            style: Palette, points, fonts and chromosome axis, shared by
                every panel.

        Returns:
            Figure object (type depends on backend).

        Raises:
            ValidationError: If a frame is empty or lacks a configured column, or
                a threshold is outside (0, 1].

        Example:
            >>> fig = plotter.plot_manhattan_stacked(
            ...     [gwas1, gwas2, gwas3],
            ...     panel_labels=["Discovery", "Replication", "Meta-analysis"],
            ... )
        """
        gwas_dfs = [to_pandas(df) for df in gwas_dfs]
        significance_threshold = resolve_threshold(
            significance_threshold, self.genomewide_threshold
        )
        n_gwas = len(gwas_dfs)
        if n_gwas == 0:
            raise ValidationError("At least one GWAS DataFrame required")

        prepared = prepare_genomewide_frames(
            gwas_dfs, config, species=self.species, style=style
        )
        specs = stacked_manhattan_specs(
            prepared,
            significance_threshold=significance_threshold,
            panel_labels=panel_labels,
            style=style,
        )
        # A titled top panel leaves the figure title no room there.
        titled = specs[0].title is not None
        return render_figure(
            self._backend,
            FigurePlan(
                panels=specs,
                figsize=figsize,
                height_ratios=[figsize[1] / n_gwas] * n_gwas,
                suptitle=title if titled else None,
                first_panel_title=None if titled else title,
                title_fontsize=style.title_fontsize,
                title_fontweight=style.title_fontweight,
                top=0.90 if titled and title else 0.95,
                hspace=None if titled else 0.1,
            ),
        )

    def plot_manhattan_qq(
        self,
        df: DataFrameLike,
        *,
        config: GenomeWideConfig = GenomeWideConfig(),
        significance_threshold: ThresholdArg = UNSET,
        show_confidence_band: bool = True,
        show_lambda: bool = True,
        figsize: Tuple[float, float] = (14, 5),
        title: Optional[str] = None,
        suggestive_threshold: Optional[float] = None,
        lambda_gc: Optional[float] = None,
        footer: Optional[str] = None,
        style: GenomeWideStyle = GenomeWideStyle(),
    ) -> Any:
        """Create side-by-side Manhattan and QQ plots.

        Displays a Manhattan plot on the left and a QQ plot on the right,
        commonly used for GWAS publication figures.

        Args:
            df: GWAS results DataFrame.
            config: Column names and chromosome order.
            significance_threshold: P-value threshold for the genome-wide
                significance line. Defaults to the plotter's
                ``genomewide_threshold``; pass None to draw no line.
            show_confidence_band: If True, show 95% confidence band on QQ plot.
            show_lambda: If True, show genomic inflation factor on QQ plot.
            figsize: Figure size as (width, height).
            title: Overall plot title.
            suggestive_threshold: P-value for a second, suggestive line on the
                Manhattan panel, such as 1e-5. None draws none.
            lambda_gc: Genomic inflation factor to show on the QQ panel, for a
                caller who computed it another way. None computes it from the
                plotted p-values.
            footer: One small italic line under both panels, or None for none.
            style: Palette, points, fonts and chromosome axis of both panels.

        Returns:
            Figure object (type depends on backend).

        Raises:
            ValidationError: If a frame is empty or lacks a configured column, or
                a threshold is outside (0, 1].

        Example:
            >>> fig = plotter.plot_manhattan_qq(gwas_df)
            >>> fig.savefig("gwas_summary.png", dpi=150)
        """
        df = to_pandas(df)
        significance_threshold = resolve_threshold(
            significance_threshold, self.genomewide_threshold
        )

        if suggestive_threshold is not None:
            suggestive_threshold = validate_threshold(
                suggestive_threshold, parameter="suggestive_threshold"
            )
        manhattan = prepare_genomewide_frames(
            [df], config, species=self.species, style=style
        )[0]
        qq = prepare_qq_data(manhattan.frame, weight_col=manhattan.weight_col)
        panels = [
            ManhattanPanelSpec(
                manhattan,
                significance_threshold=significance_threshold,
                suggestive_threshold=suggestive_threshold,
                x_label="Chromosome",
                style=style,
            ),
            QQPanelSpec(
                qq_df=qq.frame,
                show_confidence_band=show_confidence_band,
                title=qq_title(
                    qq.lambda_gc if lambda_gc is None else lambda_gc,
                    show_lambda=show_lambda,
                    compact=True,
                ),
                title_fontsize=12,
                style=style,
            ),
        ]
        return render_figure(
            self._backend,
            FigurePlan(
                panels=share_y_max(panels, style.y_headroom),
                figsize=figsize,
                n_cols=2,
                width_ratios=[style.manhattan_qq_width_ratio, 1],
                suptitle=title,
                title_fontsize=style.title_fontsize,
                title_fontweight=style.title_fontweight,
                footer=footer,
                top=0.90 if title else 0.95,
            ),
        )

    def plot_manhattan_qq_stacked(
        self,
        gwas_dfs: List[DataFrameLike],
        *,
        config: GenomeWideConfig = GenomeWideConfig(),
        significance_threshold: ThresholdArg = UNSET,
        show_confidence_band: bool = True,
        show_lambda: bool = True,
        panel_labels: Optional[List[str]] = None,
        figsize: Tuple[float, float] = (14, 8),
        title: Optional[str] = None,
        style: GenomeWideStyle = GenomeWideStyle(),
    ) -> Any:
        """Create stacked side-by-side Manhattan and QQ plots for multiple GWAS.

        Displays Manhattan+QQ pairs for each GWAS dataset, stacked vertically
        for easy comparison across studies.

        Args:
            gwas_dfs: List of GWAS results DataFrames.
            config: Column names and chromosome order, shared by every frame.
            significance_threshold: P-value threshold for the genome-wide
                significance line. Defaults to the plotter's
                ``genomewide_threshold``; pass None to draw no line.
            show_confidence_band: If True, show 95% confidence band on QQ plots.
            show_lambda: If True, show genomic inflation factor on QQ plots.
            panel_labels: List of labels for each GWAS (one per dataset).
            figsize: Figure size as (width, height).
            title: Overall plot title.
            style: Palette, points, fonts and chromosome axis, shared by
                every panel.

        Returns:
            Figure object (type depends on backend).

        Raises:
            ValidationError: If a frame is empty or lacks a configured column, or
                a threshold is outside (0, 1].

        Example:
            >>> fig = plotter.plot_manhattan_qq_stacked(
            ...     [discovery_df, replication_df],
            ...     panel_labels=["Discovery", "Replication"],
            ... )
        """
        gwas_dfs = [to_pandas(df) for df in gwas_dfs]
        significance_threshold = resolve_threshold(
            significance_threshold, self.genomewide_threshold
        )
        n_gwas = len(gwas_dfs)
        if n_gwas == 0:
            raise ValidationError("At least one GWAS DataFrame required")

        manhattans = prepare_genomewide_frames(
            gwas_dfs, config, species=self.species, style=style
        )
        specs = stacked_manhattan_specs(
            manhattans,
            significance_threshold=significance_threshold,
            panel_labels=panel_labels,
            style=style,
        )
        panels = []
        for index, (spec, prepared) in enumerate(zip(specs, manhattans)):
            qq = prepare_qq_data(prepared.frame, weight_col=prepared.weight_col)
            qq_spec = QQPanelSpec(
                qq_df=qq.frame,
                show_confidence_band=show_confidence_band,
                title=qq_title(qq.lambda_gc, show_lambda=show_lambda, compact=True),
                title_fontsize=10,
                label_fontsize=10,
                x_label="Expected $-\\log_{10}(p)$" if index == n_gwas - 1 else None,
                style=style,
            )
            panels.extend(share_y_max([spec, qq_spec], style.y_headroom))
        return render_figure(
            self._backend,
            FigurePlan(
                panels=panels,
                figsize=figsize,
                n_cols=2,
                width_ratios=[style.manhattan_qq_width_ratio, 1],
                suptitle=title,
                title_fontsize=style.title_fontsize,
                title_fontweight=style.title_fontweight,
                top=0.90 if title else 0.95,
                hspace=None if specs[0].title is not None else 0.15,
            ),
        )
