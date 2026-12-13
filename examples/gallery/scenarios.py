"""Each scenario builds its own inputs and returns a native figure."""

from collections.abc import Callable
from typing import NamedTuple

from pylocuszoom import (
    BackendType,
    ColocConfig,
    ColocPlotter,
    DisplayConfig,
    EqtlInput,
    FinemappingInput,
    LDConfig,
    LDHeatmapInput,
    LDHeatmapPlotter,
    LocusZoomPlotter,
    ManhattanPlotter,
    MiamiPlotter,
    PanelInputs,
    StatsPlotter,
)

from . import fixtures


def regional_recomb(backend: BackendType):
    genes, exons = fixtures.recombination_annotations()
    return LocusZoomPlotter(species="canine", backend=backend).plot(
        fixtures.regional().recombination,
        chrom=1,
        start=12_000_000,
        end=14_000_000,
        display=DisplayConfig(show_recombination=True, label_top_n=1),
        ld=LDConfig(lead_pos=13_000_000, ld_col="ld_r2"),
        panels=PanelInputs(genes_df=genes, exons_df=exons),
    )


def regional(backend: BackendType):
    genes, exons = fixtures.regional_annotations()
    return LocusZoomPlotter(species="canine", backend=backend).plot(
        fixtures.regional().gwas,
        chrom=1,
        start=1_000_000,
        end=2_000_000,
        display=DisplayConfig(show_recombination=False, label_top_n=1),
        ld=LDConfig(lead_pos=1_500_000, ld_col="ld_r2"),
        panels=PanelInputs(genes_df=genes, exons_df=exons),
    )


def stacked(backend: BackendType):
    data = fixtures.regional()
    genes, exons = fixtures.regional_annotations()
    return LocusZoomPlotter(species="canine", backend=backend).plot_stacked(
        [data.gwas, data.secondary],
        chrom=1,
        start=1_000_000,
        end=2_000_000,
        lead_positions=[1_500_000, 1_700_000],
        panel_labels=["Phenotype A", "Phenotype B"],
        display=DisplayConfig(show_recombination=False, label_top_n=1),
        ld=LDConfig(ld_col="ld_r2"),
        panels=PanelInputs(genes_df=genes, exons_df=exons),
    )


def eqtl(backend: BackendType):
    genes, exons = fixtures.regional_annotations()
    return LocusZoomPlotter(species="canine", backend=backend).plot_stacked(
        [fixtures.regional().gwas],
        chrom=1,
        start=1_000_000,
        end=2_000_000,
        lead_positions=[1_500_000],
        display=DisplayConfig(show_recombination=False, label_top_n=1),
        ld=LDConfig(ld_col="ld_r2"),
        panels=PanelInputs(
            genes_df=genes,
            exons_df=exons,
            eqtl=EqtlInput(data=fixtures.eqtl(), gene="SLC25A"),
        ),
    )


def finemapping(backend: BackendType):
    data = fixtures.regional()
    genes, exons = fixtures.regional_annotations()
    return LocusZoomPlotter(species="canine", backend=backend).plot_stacked(
        [data.gwas],
        chrom=1,
        start=1_000_000,
        end=2_000_000,
        lead_positions=[1_500_000],
        display=DisplayConfig(show_recombination=False, label_top_n=1),
        ld=LDConfig(ld_col="ld_r2"),
        panels=PanelInputs(
            genes_df=genes,
            exons_df=exons,
            finemapping=FinemappingInput(data=data.finemapping, cs_col="cs"),
        ),
    )


def phewas(backend: BackendType):
    return StatsPlotter(backend=backend).plot_phewas(
        fixtures.phewas(), variant_id="rs7903146"
    )


def forest(backend: BackendType):
    return StatsPlotter(backend=backend).plot_forest(
        fixtures.forest(),
        variant_id="rs7903146 (TCF7L2)",
        weight_col="weight",
        null_value=1.0,
        effect_label="Odds Ratio (T2D)",
    )


def miami(backend: BackendType):
    discovery, replication = fixtures.miami()
    return MiamiPlotter(species="human", backend=backend).plot_miami(
        discovery,
        replication,
        top_label="Discovery",
        bottom_label="Replication",
        top_threshold=5e-8,
        bottom_threshold=5e-8,
        highlight_regions=[("6", 25_000_000, 35_000_000)],  # MHC region
        figsize=(14, 8),
        title="Discovery vs Replication GWAS",
    )


def manhattan(backend: BackendType):
    return ManhattanPlotter(species="human", backend=backend).plot_manhattan(
        fixtures.manhattan(),
        significance_threshold=5e-8,
        figsize=(14, 4),
        title="Genome-wide Association Study",
    )


def qq(backend: BackendType):
    return ManhattanPlotter(backend=backend).plot_qq(
        fixtures.qq(), show_confidence_band=True, show_lambda=True, figsize=(5, 5)
    )


def manhattan_stacked(backend: BackendType):
    frames, labels = fixtures.manhattan_stacked()
    return ManhattanPlotter(species="human", backend=backend).plot_manhattan_stacked(
        frames,
        panel_labels=labels,
        significance_threshold=5e-8,
        figsize=(14, 9),
        title="Multi-cohort GWAS Comparison",
    )


def manhattan_qq(backend: BackendType):
    return ManhattanPlotter(species="human", backend=backend).plot_manhattan_qq(
        fixtures.manhattan(),
        significance_threshold=5e-8,
        show_confidence_band=True,
        show_lambda=True,
        figsize=(16, 5),
        title="GWAS Summary",
    )


def manhattan_qq_stacked(backend: BackendType):
    frames, labels = fixtures.manhattan_stacked()
    plotter = ManhattanPlotter(species="human", backend=backend)
    return plotter.plot_manhattan_qq_stacked(
        frames,
        panel_labels=labels,
        significance_threshold=5e-8,
        show_confidence_band=True,
        show_lambda=True,
        figsize=(16, 12),
        title="Multi-cohort GWAS Summary",
    )


def manhattan_qq_canine(backend: BackendType):
    return ManhattanPlotter(species="canine", backend=backend).plot_manhattan_qq(
        fixtures.canine(),
        significance_threshold=5e-8,
        show_confidence_band=True,
        show_lambda=True,
        figsize=(16, 5),
        title="Canine GWAS (38 Autosomes + X)",
    )


def ld_heatmap(backend: BackendType):
    matrix, _ = fixtures.ld_heatmap()
    return LDHeatmapPlotter(backend=backend).plot_ld_heatmap(
        matrix, matrix.index.tolist(), lead_snp="rs5", metric="r2"
    )


def regional_with_ld_heatmap(backend: BackendType):
    matrix, gwas = fixtures.ld_heatmap()
    return LocusZoomPlotter(species="canine", backend=backend).plot(
        gwas,
        chrom=1,
        start=1_000_000,
        end=2_000_000,
        ld=LDConfig(lead_pos=int(gwas.loc[5, "pos"]), ld_col="ld_r2"),
        panels=PanelInputs(
            ld_heatmap=LDHeatmapInput(matrix=matrix, snp_ids=matrix.index.tolist())
        ),
    )


def colocalization(backend: BackendType):
    gwas, eqtl = fixtures.colocalization()
    return ColocPlotter(backend=backend).plot_coloc(
        gwas_df=gwas,
        eqtl_df=eqtl,
        gwas_threshold=5e-8,
        eqtl_threshold=1e-5,
        config=ColocConfig(
            pos_col="pos", gwas_p_col="p", eqtl_p_col="p", ld_col="ld_r2"
        ),
    )


def colocalization_effect(backend: BackendType):
    gwas, eqtl = fixtures.colocalization()
    return ColocPlotter(backend=backend).plot_coloc(
        gwas_df=gwas,
        eqtl_df=eqtl,
        gwas_threshold=5e-8,
        eqtl_threshold=1e-5,
        config=ColocConfig(
            pos_col="pos",
            gwas_p_col="p",
            eqtl_p_col="p",
            gwas_effect_col="beta",
            eqtl_effect_col="slope",
            color_by_effect=True,
            h4_posterior=0.85,
        ),
    )


class Export(NamedTuple):
    plot: Callable[[BackendType], object]
    backend: BackendType
    filename: str
    title: str = "Bokeh Plot"


# File order is part of the gallery generation contract.
EXPORTS = (
    Export(regional_recomb, "matplotlib", "regional_plot_with_recomb.png"),
    Export(regional, "matplotlib", "regional_plot.png"),
    Export(stacked, "matplotlib", "stacked_plot.png"),
    Export(eqtl, "matplotlib", "eqtl_overlay.png"),
    Export(finemapping, "matplotlib", "finemapping_plot.png"),
    Export(regional_recomb, "plotly", "regional_recomb_plotly.html"),
    Export(eqtl, "plotly", "eqtl_plotly.html"),
    Export(finemapping, "plotly", "finemapping_plotly.html"),
    Export(regional_recomb, "bokeh", "regional_recomb_bokeh.html"),
    Export(eqtl, "bokeh", "eqtl_bokeh.html"),
    Export(finemapping, "bokeh", "finemapping_bokeh.html"),
    Export(phewas, "matplotlib", "phewas_plot.png"),
    Export(forest, "matplotlib", "forest_plot.png"),
    Export(miami, "matplotlib", "miami_plot.png"),
    Export(miami, "plotly", "miami_plotly.html"),
    Export(miami, "bokeh", "miami_bokeh.html"),
    Export(manhattan, "matplotlib", "manhattan_plot.png"),
    Export(qq, "matplotlib", "qq_plot.png"),
    Export(manhattan, "plotly", "manhattan_plotly.html"),
    Export(manhattan, "bokeh", "manhattan_bokeh.html", "Manhattan Plot"),
    Export(qq, "plotly", "qq_plotly.html"),
    Export(qq, "bokeh", "qq_bokeh.html", "QQ Plot"),
    Export(manhattan_stacked, "matplotlib", "manhattan_stacked.png"),
    Export(manhattan_stacked, "plotly", "manhattan_stacked_plotly.html"),
    Export(
        manhattan_stacked,
        "bokeh",
        "manhattan_stacked_bokeh.html",
        "Stacked Manhattan Plot",
    ),
    Export(manhattan_qq, "matplotlib", "manhattan_qq_sidebyside.png"),
    Export(manhattan_qq, "plotly", "manhattan_qq_plotly.html"),
    Export(manhattan_qq, "bokeh", "manhattan_qq_bokeh.html", "Manhattan + QQ Plot"),
    Export(manhattan_qq_stacked, "matplotlib", "manhattan_qq_stacked.png"),
    Export(manhattan_qq_stacked, "plotly", "manhattan_qq_stacked_plotly.html"),
    Export(
        manhattan_qq_stacked,
        "bokeh",
        "manhattan_qq_stacked_bokeh.html",
        "Stacked Manhattan + QQ Plot",
    ),
    Export(manhattan_qq_canine, "matplotlib", "manhattan_qq_canine.png"),
    Export(ld_heatmap, "matplotlib", "ld_heatmap.png"),
    Export(ld_heatmap, "plotly", "ld_heatmap_plotly.html"),
    Export(ld_heatmap, "bokeh", "ld_heatmap_bokeh.html"),
    Export(regional_with_ld_heatmap, "matplotlib", "regional_with_ld_heatmap.png"),
    Export(regional_with_ld_heatmap, "plotly", "regional_with_ld_heatmap_plotly.html"),
    Export(regional_with_ld_heatmap, "bokeh", "regional_with_ld_heatmap_bokeh.html"),
    Export(colocalization, "matplotlib", "colocalization_plot.png"),
    Export(colocalization_effect, "matplotlib", "colocalization_effect_plot.png"),
    Export(colocalization, "plotly", "colocalization_plotly.html"),
    Export(colocalization, "bokeh", "colocalization_bokeh.html"),
)

NEEDS_MAPS = (regional_recomb, regional_with_ld_heatmap)
