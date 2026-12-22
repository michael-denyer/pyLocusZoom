"""Tests for shared plotter utilities."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from pylocuszoom import (
    ColocPlotter,
    EqtlInput,
    LocusZoomPlotter,
    ManhattanPlotter,
    MiamiPlotter,
    StatsPlotter,
    ValidationError,
)
from pylocuszoom._data import prepare_pvalue_data
from pylocuszoom._plotter_utils import UNSET, resolve_threshold
from pylocuszoom.backends.matplotlib_backend import MatplotlibBackend
from pylocuszoom.panels._shared import add_significance_line


@pytest.mark.parametrize(
    "value", [True, np.bool_(True), -1, 0, 1.1, float("inf"), np.nan, "0.5", 0.1j]
)
def test_line_threshold_must_be_a_real_probability(value):
    with pytest.raises(ValidationError, match="significance_threshold"):
        resolve_threshold(value, None)
    with pytest.raises(ValidationError, match="genomewide_threshold"):
        resolve_threshold(UNSET, value)
    with pytest.raises(ValidationError, match="threshold"):
        EqtlInput(data=pd.DataFrame(), threshold=value)
    assert resolve_threshold(None, value) is None
    assert resolve_threshold(np.float64(1), value) == 1


@pytest.mark.parametrize(
    "parameter,draw",
    [
        (
            "significance_threshold",
            lambda df: LocusZoomPlotter(species=None).plot(
                df, chrom=1, start=1, end=500, significance_threshold=0
            ),
        ),
        (
            "significance_threshold",
            lambda df: ManhattanPlotter().plot_manhattan(df, significance_threshold=2),
        ),
        (
            "suggestive_threshold",
            lambda df: ManhattanPlotter().plot_manhattan_qq(df, suggestive_threshold=0),
        ),
        (
            "suggestive_threshold",
            lambda df: ManhattanPlotter().plot_manhattan(df, suggestive_threshold=2),
        ),
        (
            "suggestive_threshold",
            lambda df: ManhattanPlotter().plot_manhattan(
                df, category_col="chr", suggestive_threshold=np.nan
            ),
        ),
        (
            "suggestive_threshold",
            lambda df: ManhattanPlotter().plot_manhattan_stacked(
                [df, df], suggestive_threshold=True
            ),
        ),
        (
            "suggestive_threshold",
            lambda df: ManhattanPlotter().plot_manhattan_qq_stacked(
                [df, df], suggestive_threshold="p"
            ),
        ),
        (
            "top_threshold",
            lambda df: MiamiPlotter().plot_miami(df, df, top_threshold=0),
        ),
        (
            "bottom_threshold",
            lambda df: MiamiPlotter().plot_miami(df, df, bottom_threshold=np.inf),
        ),
        (
            "significance_threshold",
            lambda df: StatsPlotter().plot_phewas(
                df, variant_id="a", significance_threshold=0
            ),
        ),
        (
            "eqtl_threshold",
            lambda df: ColocPlotter().plot_coloc(df, df, eqtl_threshold=True),
        ),
        (
            "gwas_threshold",
            lambda df: ColocPlotter().plot_coloc(df, df, gwas_threshold="p"),
        ),
    ],
)
@pytest.mark.filterwarnings("error::RuntimeWarning")
def test_invalid_threshold_names_the_public_option_before_drawing(parameter, draw):
    df = pd.DataFrame({"chr": [1, 2], "pos": [10, 20], "p_value": [0.1, 0.01]})
    figures = plt.get_fignums()
    with pytest.raises(ValidationError, match=parameter):
        draw(df)
    assert plt.get_fignums() == figures


class TestTransformPvalues:
    """Tests for the prepare_pvalue_data utility."""

    def test_basic_transformation(self):
        """Test basic -log10 transformation."""
        df = pd.DataFrame({"p": [0.01, 0.001, 0.0001]})
        result = prepare_pvalue_data(df, "p", "regional")

        assert "neglog10p" in result.columns
        np.testing.assert_array_almost_equal(
            result["neglog10p"].values,
            [2.0, 3.0, 4.0],
            decimal=5,
        )

    def test_clipping_extreme_values(self):
        """Test that extremely small p-values are clipped to avoid -inf."""
        df = pd.DataFrame({"p": [1e-350, 1e-400]})
        result = prepare_pvalue_data(df, "p", "regional")

        # Should be clipped to 1e-300, giving -log10(1e-300) = 300
        assert np.isfinite(result["neglog10p"].iloc[0])
        assert result["neglog10p"].iloc[0] == pytest.approx(300, abs=1)

    def test_preserves_original_columns(self):
        """Test that original DataFrame columns are preserved."""
        df = pd.DataFrame({"p": [0.05], "snp": ["rs123"], "pos": [1000]})
        result = prepare_pvalue_data(df, "p", "regional")

        assert "snp" in result.columns
        assert "pos" in result.columns
        assert result["snp"].iloc[0] == "rs123"


class TestAddSignificanceLine:
    """Tests for the add_significance_line utility.

    Assertions query the rendered matplotlib axes directly per
    CLAUDE.md's observable-outputs rule.
    """

    def test_adds_line_at_threshold(self):
        """Significance line at -log10(5e-8) with red dashed style."""
        backend = MatplotlibBackend()
        fig, ax = plt.subplots()

        add_significance_line(backend, ax, 5e-8)

        lines = ax.get_lines()
        assert len(lines) == 1, "exactly one horizontal line should be drawn"
        line = lines[0]

        # Horizontal line: both y-data points equal -log10(5e-8) ≈ 7.301
        y_data = line.get_ydata()
        assert y_data[0] == pytest.approx(7.301, abs=0.01)
        assert y_data[-1] == pytest.approx(7.301, abs=0.01)

        assert line.get_color() == "red"
        assert line.get_linestyle() == "--"

    def test_skips_when_threshold_is_none(self):
        """No line is added when threshold is None."""
        backend = MatplotlibBackend()
        fig, ax = plt.subplots()

        add_significance_line(backend, ax, None)
        assert ax.get_lines() == [], "no lines should be drawn"

    def test_vertical_line_on_the_x_axis(self):
        """axis="x" draws the same dashed line vertically, in the given colour."""
        backend = MatplotlibBackend()
        fig, ax = plt.subplots()

        add_significance_line(backend, ax, 1e-5, axis="x", color="grey", alpha=0.7)

        (line,) = ax.get_lines()
        x_data = line.get_xdata()
        assert x_data[0] == pytest.approx(5.0)
        assert x_data[-1] == pytest.approx(5.0)
        assert line.get_color() == "grey"
        assert line.get_linestyle() == "--"
        assert line.get_alpha() == pytest.approx(0.7)
