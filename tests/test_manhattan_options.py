"""``suggestive_threshold``, ``footer`` and ``lambda_gc`` on the Manhattan methods."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from pylocuszoom import GenomeWideStyle, ManhattanPlotter, ValidationError
from pylocuszoom.backends import BUILTIN_BACKENDS
from tests.figure_probes import PROBES

GENOMEWIDE_LEVEL = -np.log10(5e-8)
FOOTER = "n = 2,345 dogs | GEMMA LMM"
_PHEWAS = pd.DataFrame(
    {
        "category": ["Endocrine and metabolic", "Neoplasms", "Circulatory system"],
        "p_value": [0.1, 0.01, 1e-9],
    }
)

# Each form of the four methods, and the indices of its Manhattan panels.
FORMS = {
    "manhattan": (lambda p, df, **kw: p.plot_manhattan(df, **kw), [0]),
    "categorical": (
        lambda p, df, **kw: p.plot_manhattan(_PHEWAS, category_col="category", **kw),
        [0],
    ),
    "stacked": (lambda p, df, **kw: p.plot_manhattan_stacked([df, df], **kw), [0, 1]),
    "qq": (lambda p, df, **kw: p.plot_manhattan_qq(df, **kw), [0]),
    "qq_stacked": (
        lambda p, df, **kw: p.plot_manhattan_qq_stacked([df, df], **kw),
        [0, 2],
    ),
}


def _draw(form, df, backend="matplotlib", **options):
    draw, _ = FORMS[form]
    return draw(ManhattanPlotter(species="human", backend=backend), df, **options)


def _lambdas(backend, fig):
    return [text for text in PROBES[backend].texts(fig) if text.startswith("λ")]


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("form", FORMS)
class TestEveryForm:
    """The options every method takes reach every form on every backend."""

    def test_suggestive_line_joins_the_significance_line(
        self, form, backend, manhattan_gwas_df
    ):
        fig = _draw(form, manhattan_gwas_df, backend, suggestive_threshold=1e-5)

        for panel in FORMS[form][1]:
            levels = PROBES[backend].hline_levels(fig, panel=panel)
            assert sorted(levels) == pytest.approx([5.0, GENOMEWIDE_LEVEL])

    def test_footer_is_written_once(self, form, backend, manhattan_gwas_df):
        fig = _draw(form, manhattan_gwas_df, backend, footer=FOOTER)

        assert PROBES[backend].texts(fig).count(FOOTER) == 1

    def test_defaults_draw_the_significance_line_alone(
        self, form, backend, manhattan_gwas_df
    ):
        fig = _draw(form, manhattan_gwas_df, backend)

        for panel in FORMS[form][1]:
            levels = PROBES[backend].hline_levels(fig, panel=panel)
            assert levels == pytest.approx([GENOMEWIDE_LEVEL])


@pytest.mark.parametrize("position", ["inside", "above"])
@pytest.mark.parametrize("form", FORMS)
def test_footer_clears_the_labels_and_the_rows_stay_apart(
    form, position, manhattan_gwas_df
):
    labels = {"panel_labels": ["One", "Two"]} if "stacked" in form else {}
    fig = _draw(
        form,
        manhattan_gwas_df,
        suggestive_threshold=1e-5,
        footer=FOOTER,
        style=GenomeWideStyle(panel_label_position=position, tick_rotation=90),
        **labels,
    )

    fig.canvas.draw()
    (footer,) = fig.texts
    axes = fig.get_axes()
    assert min(ax.get_tightbbox().y0 for ax in axes) > footer.get_window_extent().y1
    if position == "above" and "stacked" in form:
        upper, lower = np.array_split(axes, 2)
        assert min(ax.get_tightbbox().y0 for ax in upper) > max(
            ax.get_tightbbox().y1 for ax in lower
        )


class TestLambdaGc:
    """The QQ panels show the caller's inflation factor, each panel its own."""

    @pytest.fixture
    def frames(self, manhattan_gwas_df):
        """Three studies whose computed inflation factors differ."""
        p = manhattan_gwas_df["p_value"]
        return [manhattan_gwas_df.assign(p_value=p**power) for power in (1, 1.2, 1.5)]

    def test_single_form_shows_the_callers_value(self, manhattan_gwas_df):
        fig = _draw("qq", manhattan_gwas_df, lambda_gc=1.2345)

        assert _lambdas("matplotlib", fig) == ["λ = 1.234"]

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_each_stacked_panel_shows_its_own_value(self, frames, backend):
        plotter = ManhattanPlotter(species="human", backend=backend)

        computed = _lambdas(backend, plotter.plot_manhattan_qq_stacked(frames))
        fig = plotter.plot_manhattan_qq_stacked(frames, lambda_gc=[1.01, None, 1.03])

        assert len(set(computed)) == 3
        assert _lambdas(backend, fig) == ["λ = 1.010", computed[1], "λ = 1.030"]

    @pytest.mark.parametrize("container", [tuple, np.array, pd.Series])
    def test_any_sequence_of_values_is_accepted(self, frames, container):
        fig = ManhattanPlotter(species="human").plot_manhattan_qq_stacked(
            frames, lambda_gc=container([1.01, 1.02, 1.03])
        )

        assert _lambdas("matplotlib", fig) == ["λ = 1.010", "λ = 1.020", "λ = 1.030"]

    @pytest.mark.parametrize("container", [list, np.array, pd.Series])
    def test_a_nan_entry_is_computed(self, frames, container):
        """A float array or Series holds a missing entry as NaN, not None."""
        plotter = ManhattanPlotter(species="human")

        computed = _lambdas("matplotlib", plotter.plot_manhattan_qq_stacked(frames))
        fig = plotter.plot_manhattan_qq_stacked(
            frames, lambda_gc=container([1.01, np.nan, 1.03])
        )

        assert _lambdas("matplotlib", fig) == ["λ = 1.010", computed[1], "λ = 1.030"]

    @pytest.mark.parametrize(
        "value", [1.05, np.float64(1.05), "1.05", [], [1.05], [1.0] * 4, [[1.0]] * 3]
    )
    def test_anything_but_one_value_per_frame_is_rejected(self, frames, value):
        figures = plt.get_fignums()

        with pytest.raises(ValidationError, match=r"lambda_gc .*one value per .*\(3\)"):
            ManhattanPlotter(species="human").plot_manhattan_qq_stacked(
                frames, lambda_gc=value
            )

        assert plt.get_fignums() == figures
