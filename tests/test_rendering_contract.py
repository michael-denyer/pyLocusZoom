"""Contract tests for what each family's panels send through the backend seam."""

from types import SimpleNamespace

import pandas as pd
import pytest

from pylocuszoom import GenomeWideConfig, GenomeWideStyle
from pylocuszoom._figure import FigurePlan, render_figure
from pylocuszoom.backends import BUILTIN_BACKENDS, get_backend
from pylocuszoom.colors import LEAD_SNP_HIGHLIGHT_COLOR, SECONDARY_HIGHLIGHT_COLOR
from pylocuszoom.manhattan import prepare_categorical_data, prepare_genomewide_frames
from pylocuszoom.panels.manhattan import ManhattanPanelSpec
from pylocuszoom.panels.miami import MiamiRequest, miami_plan
from pylocuszoom.panels.qq import QQPanelSpec, qq_title
from pylocuszoom.qq import prepare_qq_data


class RecordingBackend:
    """Small primitive adapter that records every backend call it receives."""

    def __init__(self):
        self.calls = []

    def _record(self, name, *args, **kwargs):
        self.calls.append((name, args, kwargs))
        return SimpleNamespace()

    def create_figure(self, **kwargs):
        self._record("create_figure", **kwargs)
        n_panels = len(kwargs["height_ratios"])
        return SimpleNamespace(), [SimpleNamespace() for _ in range(n_panels)]

    def create_figure_grid(self, **kwargs):
        self._record("create_figure_grid", **kwargs)
        n_axes = kwargs["n_rows"] * kwargs["n_cols"]
        return SimpleNamespace(), [SimpleNamespace() for _ in range(n_axes)]

    def finalize_layout(self, *args, **kwargs):
        self._record("finalize_layout", *args, **kwargs)

    def set_footer(self, *args, **kwargs):
        self._record("set_footer", *args, **kwargs)

    def scatter(self, *args, **kwargs):
        return self._record("scatter", *args, **kwargs)

    def fill_between(self, *args, **kwargs):
        return self._record("fill_between", *args, **kwargs)

    def line(self, *args, **kwargs):
        return self._record("line", *args, **kwargs)

    def axhline(self, *args, **kwargs):
        return self._record("axhline", *args, **kwargs)

    def set_xlim(self, *args, **kwargs):
        self._record("set_xlim", *args, **kwargs)

    def set_ylim(self, *args, **kwargs):
        self._record("set_ylim", *args, **kwargs)

    def set_xticks(self, *args, **kwargs):
        self._record("set_xticks", *args, **kwargs)

    def set_xlabel(self, *args, **kwargs):
        self._record("set_xlabel", *args, **kwargs)

    def set_ylabel(self, *args, **kwargs):
        self._record("set_ylabel", *args, **kwargs)

    def set_title(self, *args, **kwargs):
        self._record("set_title", *args, **kwargs)

    def set_suptitle(self, *args, **kwargs):
        self._record("set_suptitle", *args, **kwargs)

    def add_panel_label(self, *args, **kwargs):
        self._record("add_panel_label", *args, **kwargs)

    def set_yticks(self, *args, **kwargs):
        self._record("set_yticks", *args, **kwargs)

    def axvline(self, *args, **kwargs):
        return self._record("axvline", *args, **kwargs)

    def add_text(self, *args, **kwargs):
        return self._record("add_text", *args, **kwargs)

    def add_legend(self, *args, **kwargs):
        return self._record("add_legend", *args, **kwargs)

    def format_xaxis_mb(self, *args, **kwargs):
        self._record("format_xaxis_mb", *args, **kwargs)

    def hide_yaxis(self, *args, **kwargs):
        self._record("hide_yaxis", *args, **kwargs)

    def add_rectangle(self, *args, **kwargs):
        return self._record("add_rectangle", *args, **kwargs)

    def add_polygon(self, *args, **kwargs):
        return self._record("add_polygon", *args, **kwargs)

    def add_heatmap(self, *args, **kwargs):
        return self._record("add_heatmap", *args, **kwargs)

    def errorbar_h(self, *args, **kwargs):
        return self._record("errorbar_h", *args, **kwargs)

    def add_region_highlight(self, *args, **kwargs):
        self._record("add_region_highlight", *args, **kwargs)

    def create_twin_axis(self, *args, **kwargs):
        return self._record("create_twin_axis", *args, **kwargs)

    def set_secondary_ylim(self, *args, **kwargs):
        self._record("set_secondary_ylim", *args, **kwargs)

    def set_secondary_ylabel(self, *args, **kwargs):
        self._record("set_secondary_ylabel", *args, **kwargs)


@pytest.fixture
def prepared_data():
    df = pd.DataFrame(
        {
            "chr": [1, 1, 2, 2],
            "pos": [1_000_000, 2_000_000, 1_000_000, 2_000_000],
            "p_value": [1e-8, 0.01, 1e-6, 0.5],
        }
    )
    return (
        prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[0],
        prepare_qq_data(df),
    )


def _manhattan_plan(manhattan):
    """The single Manhattan figure, as ManhattanPlotter.plot_manhattan builds it."""
    panel = ManhattanPanelSpec(
        manhattan,
        significance_threshold=5e-8,
        x_label="Chromosome",
        title="Contract Manhattan",
    )
    return FigurePlan(panels=[panel], figsize=(12, 5))


def _qq_plan(qq):
    """The single QQ figure, as ManhattanPlotter.plot_qq builds it."""
    panel = QQPanelSpec(
        qq_df=qq.frame,
        show_confidence_band=True,
        title=qq_title(qq.lambda_gc, show_lambda=True, compact=False),
        title_fontsize=14,
    )
    return FigurePlan(panels=[panel], figsize=(6, 6))


def test_manhattan_panel_owns_its_policy(prepared_data):
    manhattan_df, _ = prepared_data
    backend = RecordingBackend()

    render_figure(backend, _manhattan_plan(manhattan_df))

    names = [name for name, _, _ in backend.calls]
    assert names[:5] == ["create_figure", "scatter", "scatter", "axhline", "add_legend"]
    assert names[-1] == "finalize_layout"
    assert "set_title" in names
    assert "set_xticks" in names


@pytest.mark.parametrize("categorical", [False, True])
def test_manhattan_draws_only_present_groups_in_palette_order(categorical):
    frame = pd.DataFrame(
        {
            "chr": ["1", "2", "2", "extraB", "extraA"],
            "pos": [50, 100, 20, 4, 2],
            "p_value": [1e-2, 1e-1, 1e-3, 1e-4, 1e-5],
        },
        index=pd.Index([8] * 5, name="_cat_str" if categorical else "pos"),
    )
    order = ["2", "X", "1"]
    palette = ["#aa0000", "#bb0000", "#cc0000", "#dd0000", "#ee0000"]
    if categorical:
        prepared = prepare_categorical_data(
            frame, "chr", category_order=order, palette=palette
        )
    else:
        (prepared,) = prepare_genomewide_frames(
            [frame],
            GenomeWideConfig(custom_chrom_order=order),
            species=None,
            style=GenomeWideStyle(palette=palette),
        )
    backend = RecordingBackend()
    render_figure(backend, _manhattan_plan(prepared))
    # Genomic points are position-sorted. Categorical points keep input order.
    assert [
        (kwargs["colors"], args[2].tolist())
        for name, args, kwargs in backend.calls
        if name == "scatter"
    ] == [
        (palette[0], [1, 3] if categorical else [3, 1]),
        (palette[2], [2]),
        (palette[3], [5]),
        (palette[4], [4]),
    ]


def test_qq_panel_owns_its_policy(prepared_data):
    _, qq_df = prepared_data
    backend = RecordingBackend()

    render_figure(backend, _qq_plan(qq_df))

    names = [name for name, _, _ in backend.calls]
    assert names[0] == "create_figure"
    assert "fill_between" in names
    assert "line" in names
    assert "scatter" in names
    assert names[-1] == "finalize_layout"


@pytest.mark.parametrize("backend_name", BUILTIN_BACKENDS)
def test_same_prepared_intent_renders_on_each_builtin_backend(
    backend_name, prepared_data
):
    """All built-in adapters accept the same prepared rendering intent."""
    manhattan_df, qq_df = prepared_data
    backend = get_backend(backend_name)
    figures = [
        render_figure(backend, _manhattan_plan(manhattan_df)),
        render_figure(backend, _qq_plan(qq_df)),
    ]
    assert all(figure is not None for figure in figures)


def test_miami_highlight_reaches_the_backend(prepared_data):
    """A requested highlight region is drawn through add_region_highlight."""
    manhattan_df, _ = prepared_data
    backend = RecordingBackend()

    plan = miami_plan(
        MiamiRequest(
            top=manhattan_df,
            bottom=manhattan_df,
            hover=None,
            rs_col=None,
            top_threshold=None,
            bottom_threshold=None,
            top_label=None,
            bottom_label=None,
            top_annotations=(),
            bottom_annotations=(),
            highlights=(("1", 1_000_000, 2_000_000),),
            highlight_color="yellow",
            highlight_alpha=0.3,
            figsize=(12, 8),
            title=None,
        ),
    )
    figure = render_figure(backend, plan)

    assert figure is not None
    assert [name for name, _, _ in backend.calls].count("add_region_highlight") == 1


def test_ld_heatmap_panel_owns_its_policy():
    """LDHeatmapPanel drives the heatmap, its scale, ticks, and layout."""
    import numpy as np

    from pylocuszoom.panels.ld_heatmap import LDHeatmapPanel

    backend = RecordingBackend()

    panel = LDHeatmapPanel(
        data=np.eye(3),
        snp_ids=["rs1", "rs2", "rs3"],
        lead_idx=0,
        highlight_indices=[2],
        metric="dprime",
        title="Contract Heatmap",
        show_colorbar=True,
    )
    render_figure(backend, FigurePlan(panels=[panel], figsize=(8.0, 8.0)))

    names = [name for name, _, _ in backend.calls]
    assert names[0] == "create_figure"
    assert names[-1] == "finalize_layout"
    assert names.count("add_heatmap") == 1
    outlines = [kwargs for name, _, kwargs in backend.calls if name == "add_rectangle"]
    assert [outline["edgecolor"] for outline in outlines] == (
        [LEAD_SNP_HIGHLIGHT_COLOR] * 3 + [SECONDARY_HIGHLIGHT_COLOR] * 3
    )
    assert "set_xticks" in names and "set_yticks" in names
    assert "set_title" in names

    heatmap = next(kwargs for name, _, kwargs in backend.calls if name == "add_heatmap")
    assert heatmap["colorbar_label"] == "D'"


def test_ld_heatmap_panel_skips_the_colorbar_when_not_asked():
    import numpy as np

    from pylocuszoom.panels.ld_heatmap import LDHeatmapPanel

    backend = RecordingBackend()

    panel = LDHeatmapPanel(
        data=np.eye(2),
        snp_ids=["rs1", "rs2"],
        lead_idx=None,
        highlight_indices=[],
        metric="r2",
        title=None,
        show_colorbar=False,
    )
    render_figure(backend, FigurePlan(panels=[panel], figsize=(8.0, 8.0)))

    names = [name for name, _, _ in backend.calls]
    heatmap = next(kwargs for name, _, kwargs in backend.calls if name == "add_heatmap")
    assert heatmap["colorbar_label"] is None
    assert "add_rectangle" not in names
    assert "set_title" not in names


def test_phewas_panel_owns_its_policy():
    """PheWAS grouping, the significance line, and axis policy live above the seam."""
    from pylocuszoom.panels.stats import PhewasPanel

    backend = RecordingBackend()
    df = pd.DataFrame(
        {
            "phenotype": ["a", "b", "c"],
            "p_value": [1e-9, 1e-4, 0.3],
            "neglog10p": [9.0, 4.0, 0.52],
            "category": ["x", "x", "y"],
        }
    )

    panel = PhewasPanel.from_frame(
        df,
        variant_id="rs1",
        phenotype_col="phenotype",
        p_col="p_value",
        category_col="category",
        effect_col=None,
        significance_threshold=5e-8,
    )
    render_figure(backend, FigurePlan(panels=[panel], figsize=(10.0, 8.0)))

    names = [name for name, _, _ in backend.calls]
    assert names[0] == "create_figure"
    assert names[-1] == "finalize_layout"
    # One scatter per category, not one per phenotype.
    assert names.count("scatter") == 2
    assert names.count("axvline") == 1
    assert "set_yticks" in names


def test_phewas_panel_draws_no_significance_line_for_none():
    from pylocuszoom.panels.stats import PhewasPanel

    backend = RecordingBackend()
    df = pd.DataFrame(
        {
            "phenotype": ["a"],
            "p_value": [1e-9],
            "neglog10p": [9.0],
            "category": ["x"],
        }
    )

    panel = PhewasPanel.from_frame(
        df,
        variant_id="rs1",
        phenotype_col="phenotype",
        p_col="p_value",
        category_col="category",
        effect_col=None,
        significance_threshold=None,
    )
    render_figure(backend, FigurePlan(panels=[panel], figsize=(10.0, 8.0)))

    assert "axvline" not in [name for name, _, _ in backend.calls]


def test_forest_panel_owns_its_policy():
    """Forest error bars, markers, null line, and x-padding live above the seam."""
    from pylocuszoom.panels.stats import ForestPanel

    backend = RecordingBackend()
    df = pd.DataFrame(
        {
            "study": ["A", "B"],
            "beta": [0.1, 0.4],
            "ci_lower": [0.0, 0.2],
            "ci_upper": [0.2, 0.6],
        }
    )

    panel = ForestPanel.from_frame(
        df,
        variant_id="rs1",
        study_col="study",
        effect_col="beta",
        ci_lower_col="ci_lower",
        ci_upper_col="ci_upper",
        weight_col=None,
        null_value=0.0,
        effect_label="Beta",
    )
    render_figure(backend, FigurePlan(panels=[panel], figsize=(8.0, 6.0)))

    names = [name for name, _, _ in backend.calls]
    assert names[0] == "create_figure"
    assert names[-1] == "finalize_layout"
    # One batched errorbar and one batched scatter, not one call per study.
    assert names.count("errorbar_h") == 1
    assert names.count("scatter") == 1
    assert names.count("axvline") == 1

    xlim = next(args for name, args, _ in backend.calls if name == "set_xlim")
    # 10% padding either side of the CI span, which spans 0.0 to 0.6.
    assert xlim[1:] == pytest.approx((-0.06, 0.66))


def test_coloc_panel_owns_its_policy():
    """Colocalisation axes, thresholds, legend, and layout live above the seam."""
    from pylocuszoom.config import ColocConfig
    from pylocuszoom.panels.coloc import ColocPanel

    backend = RecordingBackend()
    positions = [100, 200, 300]
    panel = ColocPanel.from_frames(
        pd.DataFrame(
            {"pos": positions, "p_gwas": [1e-8, 1e-3, 0.2], "rs": ["a", "b", "c"]}
        ),
        pd.DataFrame({"pos": positions, "p_eqtl": [1e-6, 1e-2, 0.5]}),
        ColocConfig(lead_snp="a", h4_posterior=0.92),
        gwas_threshold=5e-8,
        eqtl_threshold=1e-5,
        title="Contract Coloc",
    )
    render_figure(backend, FigurePlan(panels=[panel], figsize=(8.0, 8.0)))

    names = [name for name, _, _ in backend.calls]
    assert names[0] == "create_figure"
    assert names[-1] == "finalize_layout"
    assert "scatter" in names
    # One threshold line per axis.
    assert names.count("axhline") == 1
    assert names.count("axvline") == 1
    assert "set_xlabel" in names and "set_ylabel" in names
    assert "set_title" in names
    # The lead's id, the correlation and the H4 posterior are annotations.
    texts = [args[3] for name, args, _ in backend.calls if name == "add_text"]
    assert texts[0] == "a"
    assert texts[1].startswith("r = ")
    assert texts[2] == "H4 PP = 0.920"
