"""Tests for LDHeatmapPlotter class."""

import matplotlib.colors as mcolors
import numpy as np
import pandas as pd
import pytest

from pylocuszoom import LDHeatmapInput, ValidationError
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.colors import (
    LD_NA_COLOR,
    LEAD_SNP_HIGHLIGHT_COLOR,
    SECONDARY_HIGHLIGHT_COLOR,
)
from pylocuszoom.ld_heatmap_plotter import LDHeatmapPlotter
from tests.conftest import FIGURE_TYPES
from tests.figure_probes import PROBES

LEAD_OUTLINE = LEAD_SNP_HIGHLIGHT_COLOR.lower()
SECONDARY_OUTLINE = SECONDARY_HIGHLIGHT_COLOR.lower()


def drawn_cells(fig):
    """Return the heatmap values drawn on the main axis, NaN where masked."""
    (image,) = fig.get_axes()[0].collections
    return np.ma.filled(image.get_array().astype(float), np.nan)


def outline_colors(fig):
    """Return the hex edge colour of every highlight rectangle, in draw order."""
    return [
        mcolors.to_hex(patch.get_edgecolor()) for patch in fig.get_axes()[0].patches
    ]


def tick_labels(fig):
    """Return the x and y tick label text of the main axis."""
    ax = fig.get_axes()[0]
    return (
        [tick.get_text() for tick in ax.get_xticklabels()],
        [tick.get_text() for tick in ax.get_yticklabels()],
    )


@pytest.fixture
def sample_ld_matrix():
    """Create sample 5x5 LD matrix."""
    snp_ids = [f"rs{i}" for i in range(1, 6)]
    # Symmetric matrix with realistic LD pattern (high LD decays with distance)
    values = np.array(
        [
            [1.0, 0.9, 0.7, 0.4, 0.2],
            [0.9, 1.0, 0.8, 0.5, 0.3],
            [0.7, 0.8, 1.0, 0.6, 0.4],
            [0.4, 0.5, 0.6, 1.0, 0.7],
            [0.2, 0.3, 0.4, 0.7, 1.0],
        ]
    )
    return pd.DataFrame(values, index=snp_ids, columns=snp_ids)


@pytest.fixture
def small_ld_matrix():
    """Create small 3x3 LD matrix."""
    values = np.array(
        [
            [1.0, 0.8, 0.5],
            [0.8, 1.0, 0.6],
            [0.5, 0.6, 1.0],
        ]
    )
    return pd.DataFrame(
        values, index=["rs1", "rs2", "rs3"], columns=["rs1", "rs2", "rs3"]
    )


class TestPlotLDHeatmap:
    """Tests for plot_ld_heatmap method."""

    def test_options_after_the_snp_ids_are_keyword_only(self, small_ld_matrix):
        """The matrix and its SNP ids are positional; every option is named."""
        from pylocuszoom.ld_heatmap_plotter import LDHeatmapPlotter

        with pytest.raises(TypeError):
            LDHeatmapPlotter().plot_ld_heatmap(small_ld_matrix, None, "rs1")

    @pytest.mark.parametrize("as_dataframe", [True, False])
    def test_dataframe_and_array_draw_the_same_cells(
        self, small_ld_matrix, as_dataframe
    ):
        """Assert a DataFrame and its values draw the same lower triangle and labels."""
        plotter = LDHeatmapPlotter()
        matrix = small_ld_matrix if as_dataframe else small_ld_matrix.values

        fig = plotter.plot_ld_heatmap(matrix, snp_ids=["rs1", "rs2", "rs3"])

        np.testing.assert_array_equal(
            drawn_cells(fig),
            np.array(
                [
                    [1.0, np.nan, np.nan],
                    [0.8, 1.0, np.nan],
                    [0.5, 0.6, 1.0],
                ]
            ),
        )
        assert tick_labels(fig) == (["rs1", "rs2", "rs3"], ["rs1", "rs2", "rs3"])

    def test_raises_for_non_square_matrix(self):
        """Test that non-square matrix raises ValueError."""
        plotter = LDHeatmapPlotter()
        matrix = np.array([[1.0, 0.5], [0.5, 1.0], [0.3, 0.4]])  # 3x2 matrix

        with pytest.raises(ValueError, match="square"):
            plotter.plot_ld_heatmap(matrix)

    def test_uses_dataframe_index_for_snp_ids(self, small_ld_matrix):
        """Assert the DataFrame index labels the axes when snp_ids is not given."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix)

        expected = list(small_ld_matrix.index)
        assert tick_labels(fig) == (expected, expected)

    def test_uses_provided_snp_ids(self):
        """Test that provided snp_ids are used."""
        plotter = LDHeatmapPlotter()
        matrix = np.array(
            [
                [1.0, 0.8],
                [0.8, 1.0],
            ]
        )
        custom_ids = ["snp_a", "snp_b"]
        fig = plotter.plot_ld_heatmap(matrix, snp_ids=custom_ids)

        assert tick_labels(fig) == (custom_ids, custom_ids)

    def test_lead_snp_parameter(self, small_ld_matrix):
        """Assert the lead SNP is outlined in the lead colour, one cell per SNP."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, lead_snp="rs1")

        assert outline_colors(fig) == [LEAD_OUTLINE] * 3

    def test_raises_for_invalid_lead_snp(self, small_ld_matrix):
        """Test that invalid lead_snp raises ValueError."""
        plotter = LDHeatmapPlotter()

        with pytest.raises(ValueError, match="lead_snp"):
            plotter.plot_ld_heatmap(small_ld_matrix, lead_snp="invalid_snp")

    def test_highlight_snps_parameter(self, sample_ld_matrix):
        """Assert every highlighted SNP is outlined in the secondary colour."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(
            sample_ld_matrix,
            lead_snp="rs1",
            highlight_snps=["rs2", "rs3"],
        )

        assert outline_colors(fig) == [LEAD_OUTLINE] * 5 + [SECONDARY_OUTLINE] * 10

    def test_raises_for_invalid_highlight_snps(self, small_ld_matrix):
        """Test that invalid highlight_snps raises ValueError."""
        plotter = LDHeatmapPlotter()

        with pytest.raises(ValueError, match="highlight_snp"):
            plotter.plot_ld_heatmap(
                small_ld_matrix,
                highlight_snps=["invalid_snp"],
            )

    def test_metric_r2_label(self, small_ld_matrix):
        """Assert metric='r2' labels the colorbar R²."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, metric="r2")

        assert fig.get_axes()[1].get_ylabel() == "R²"

    def test_rejects_an_unknown_metric(self, small_ld_matrix):
        """'R2' used to label an R² matrix D′, the colour bar of any non-'r2'."""
        with pytest.raises(ValidationError, match="metric"):
            LDHeatmapPlotter().plot_ld_heatmap(small_ld_matrix, metric="R2")

    def test_metric_dprime_label(self, small_ld_matrix):
        """Assert metric='dprime' labels the colorbar D'."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, metric="dprime")

        assert fig.get_axes()[1].get_ylabel() == "D'"

    def test_figsize_parameter(self, small_ld_matrix):
        """Test that figsize parameter is respected."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, figsize=(10, 10))

        width, height = fig.get_size_inches()
        assert width == 10
        assert height == 10

    def test_title_parameter(self, small_ld_matrix):
        """Test that title parameter is set."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, title="Test LD Heatmap")
        assert fig is not None

        # Verify title is set (matplotlib-specific)
        axes = fig.get_axes()
        assert len(axes) >= 1
        # Title is set on the axes
        title_text = axes[0].get_title()
        assert "Test LD Heatmap" in title_text

    def test_show_colorbar_true(self, small_ld_matrix):
        """Test that colorbar is shown when show_colorbar=True."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, show_colorbar=True)

        # Matplotlib figures with colorbar have more axes
        axes = fig.get_axes()
        assert len(axes) >= 2  # Main plot + colorbar

    def test_show_colorbar_false(self, small_ld_matrix):
        """Test that colorbar is hidden when show_colorbar=False."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, show_colorbar=False)

        # Without colorbar, should have only main plot axis
        axes = fig.get_axes()
        assert len(axes) == 1

    def test_plotly_show_colorbar_false_hides_scale(self, small_ld_matrix):
        """Plotly honours show_colorbar=False rather than always showing it."""
        plotter = LDHeatmapPlotter(backend="plotly")
        fig = plotter.plot_ld_heatmap(small_ld_matrix, show_colorbar=False)

        assert [trace.showscale for trace in fig.data] == [False]

    def test_plotly_show_colorbar_true_shows_scale(self, small_ld_matrix):
        """Plotly still renders the scale when the caller asks for it."""
        plotter = LDHeatmapPlotter(backend="plotly")
        fig = plotter.plot_ld_heatmap(small_ld_matrix, show_colorbar=True)

        assert [trace.showscale for trace in fig.data] == [True]

    def test_plotly_colorbar_title_follows_metric(self, small_ld_matrix):
        """The label passed to add_colorbar reaches the Plotly colorbar title."""
        plotter = LDHeatmapPlotter(backend="plotly")

        r2_fig = plotter.plot_ld_heatmap(small_ld_matrix, metric="r2")
        dprime_fig = plotter.plot_ld_heatmap(small_ld_matrix, metric="dprime")

        assert r2_fig.data[0].colorbar.title.text == "R²"
        assert dprime_fig.data[0].colorbar.title.text == "D'"


class TestLDHeatmapBackends:
    """Tests for LDHeatmapPlotter with different backends."""

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_returns_the_backends_figure_type(self, backend, small_ld_matrix):
        """Each backend returns its own figure type."""
        plotter = LDHeatmapPlotter(backend=backend)
        fig = plotter.plot_ld_heatmap(small_ld_matrix)

        assert isinstance(fig, FIGURE_TYPES[backend])

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_missing_ld_is_grey_and_distinct_from_masked_and_zero(self, backend):
        values = np.array([[1.0, np.nan, 0.0], [np.nan, 1.0, 0.5], [0.0, 0.5, 1.0]])
        fig = LDHeatmapPlotter(backend=backend).plot_ld_heatmap(values)
        cell_color = PROBES[backend].heatmap_cell_color
        assert cell_color(fig, row=1, col=0) == LD_NA_COLOR.lower()
        assert cell_color(fig, row=0, col=1) is None
        assert cell_color(fig, row=2, col=0) == "#ffffff"


class TestLDHeatmapEdgeCases:
    """Tests for edge cases in LDHeatmapPlotter."""

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    def test_matrix_with_no_snps_is_rejected(self, backend):
        """Every backend rejects a 0x0 matrix at intake instead of drawing it."""
        plotter = LDHeatmapPlotter(backend=backend)

        with pytest.raises(ValidationError, match="at least one SNP"):
            plotter.plot_ld_heatmap(np.empty((0, 0)))

    def test_single_snp_matrix_draws_one_cell(self):
        """Assert a 1x1 matrix draws its single cell and label."""
        plotter = LDHeatmapPlotter()
        matrix = pd.DataFrame([[1.0]], index=["rs1"], columns=["rs1"])

        fig = plotter.plot_ld_heatmap(matrix)

        np.testing.assert_array_equal(drawn_cells(fig), np.array([[1.0]]))
        assert tick_labels(fig) == (["rs1"], ["rs1"])

    def test_all_nan_matrix_colors_the_entire_lower_triangle_grey(self):
        plotter = LDHeatmapPlotter()
        values = np.array(
            [
                [np.nan, np.nan],
                [np.nan, np.nan],
            ]
        )
        matrix = pd.DataFrame(values, index=["rs1", "rs2"], columns=["rs1", "rs2"])

        fig = plotter.plot_ld_heatmap(matrix)

        cell_color = PROBES["matplotlib"].heatmap_cell_color
        assert [cell_color(fig, row, col) for row, col in [(0, 0), (1, 0), (1, 1)]] == [
            LD_NA_COLOR.lower()
        ] * 3

    def test_diagonal_only_values(self):
        """Assert an identity matrix draws ones on the diagonal and zeros below."""
        plotter = LDHeatmapPlotter()
        matrix = pd.DataFrame(
            np.eye(3),
            index=["rs1", "rs2", "rs3"],
            columns=["rs1", "rs2", "rs3"],
        )

        fig = plotter.plot_ld_heatmap(matrix)

        np.testing.assert_array_equal(
            drawn_cells(fig),
            np.array(
                [
                    [1.0, np.nan, np.nan],
                    [0.0, 1.0, np.nan],
                    [0.0, 0.0, 1.0],
                ]
            ),
        )

    def test_empty_highlight_snps_list(self, small_ld_matrix):
        """Assert an empty highlight_snps list outlines nothing."""
        plotter = LDHeatmapPlotter()
        fig = plotter.plot_ld_heatmap(small_ld_matrix, highlight_snps=[])

        assert outline_colors(fig) == []

    def test_snp_ids_length_mismatch(self):
        """Test that mismatched snp_ids length raises ValueError."""
        plotter = LDHeatmapPlotter()
        matrix = np.array(
            [
                [1.0, 0.8, 0.5],
                [0.8, 1.0, 0.6],
                [0.5, 0.6, 1.0],
            ]
        )
        # Provide wrong number of snp_ids
        with pytest.raises(ValueError, match="length"):
            plotter.plot_ld_heatmap(
                matrix, snp_ids=["rs1", "rs2"]
            )  # Only 2 for 3x3 matrix


class TestLDHeatmapHighlighting:
    """Tests for SNP highlighting functionality."""

    @pytest.mark.parametrize("backend_name", BUILTIN_BACKENDS)
    def test_lead_snp_row_and_column_are_outlined(self, backend_name, sample_ld_matrix):
        """Outline the lead SNP's row and column, in the lead colour, per cell."""
        plotter = LDHeatmapPlotter(backend=backend_name)
        fig = plotter.plot_ld_heatmap(sample_ld_matrix, lead_snp="rs3")

        centres = sorted(
            box.centre
            for box in PROBES[backend_name].boxes(fig)
            if box.edgecolor == LEAD_OUTLINE
        )
        assert centres == [(0.0, 2.0), (1.0, 2.0), (2.0, 2.0), (2.0, 3.0), (2.0, 4.0)]

    def test_multiple_highlights_matplotlib(self, sample_ld_matrix):
        """Test multiple SNP highlights with different colors."""
        plotter = LDHeatmapPlotter(backend="matplotlib")
        fig = plotter.plot_ld_heatmap(
            sample_ld_matrix,
            lead_snp="rs1",
            highlight_snps=["rs3", "rs5"],
        )

        axes = fig.get_axes()
        main_ax = axes[0]

        # Should have multiple patches for all highlights
        patches = [p for p in main_ax.patches if hasattr(p, "get_edgecolor")]
        assert len(patches) > 0


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("order", [slice(None, None, -1), [2, 0, 1], [1, 2, 0]])
@pytest.mark.parametrize("numeric_labels", [False, True])
def test_heatmap_aligns_permuted_dataframe_columns(
    small_ld_matrix, numeric_labels, order, backend
):
    if numeric_labels:
        small_ld_matrix.index = small_ld_matrix.columns = pd.RangeIndex(
            len(small_ld_matrix)
        )
    plotter = LDHeatmapPlotter(backend=backend)
    probe = PROBES[backend]
    expected = probe.ld_cells(plotter.plot_ld_heatmap(small_ld_matrix))
    actual = probe.ld_cells(plotter.plot_ld_heatmap(small_ld_matrix.iloc[:, order]))
    assert actual == expected


def test_heatmap_accepts_numeric_ids_read_from_csv(small_ld_matrix, tmp_path):
    # read_csv parses a numeric index as int but keeps header labels as str.
    small_ld_matrix.index = small_ld_matrix.columns = [101, 202, 303]
    path = tmp_path / "ld.csv"
    small_ld_matrix.iloc[:, ::-1].to_csv(path)
    from_csv = pd.read_csv(path, index_col=0)
    plotter = LDHeatmapPlotter()
    expected = drawn_cells(plotter.plot_ld_heatmap(small_ld_matrix))
    actual = drawn_cells(plotter.plot_ld_heatmap(from_csv))
    np.testing.assert_allclose(actual, expected, equal_nan=True)


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_display_names_preserve_snp_pairs_on_both_axes(small_ld_matrix, backend):
    names = ["GENE_A", "GENE_B", "GENE_C"]
    plotter = LDHeatmapPlotter(backend=backend)
    shuffled = small_ld_matrix.iloc[:, [1, 0, 2]]
    with pytest.raises(ValidationError, match=r"plot_ld_heatmap.*display_names"):
        plotter.plot_ld_heatmap(shuffled, snp_ids=names)

    mapping = dict(zip(shuffled.index, names))
    fig = plotter.plot_ld_heatmap(shuffled, display_names=mapping)
    probe = PROBES[backend]
    assert probe.ld_cells(fig) == probe.ld_cells(
        plotter.plot_ld_heatmap(small_ld_matrix)
    )
    assert probe.xticks(fig)[1] == names
    assert probe.ytick_labels(fig) == names


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_numeric_csv_display_names_cannot_move_the_lead_or_cells(backend):
    matrix = pd.DataFrame(
        [[0.1, 1, 0.9], [1, 0.1, 0.3], [0.3, 0.9, 1]],
        index=[101, 202, 303],
        columns=["202", "101", "303"],
    )
    plotter = LDHeatmapPlotter(backend=backend)
    fig = plotter.plot_ld_heatmap(
        matrix, display_names={101: "202", 202: "101", 303: "303"}, lead_snp="101"
    )
    probe = PROBES[backend]
    assert probe.xticks(fig)[1] == ["202", "101", "303"]
    assert probe.ytick_labels(fig) == ["202", "101", "303"]
    assert [v for _, _, v in probe.ld_cells(fig)] == [1, 0.1, 1, 0.9, 0.3, 1]
    reference = plotter.plot_ld_heatmap(matrix, lead_snp="101")
    assert probe.boxes(fig) == probe.boxes(reference)


@pytest.mark.parametrize(
    "names",
    [
        ["a", "b"],
        {"a": "X"},
        {"a": "X", "c": "Y"},
        {"a": "X", "b": "X"},
        {"a": "X", "b": ""},
        {"a": "X", "b": None},
        {1: "X", "1": "Y"},
    ],
)
def test_ambiguous_display_names_are_rejected(names):
    with pytest.raises(ValidationError, match="display_names"):
        LDHeatmapPlotter().plot_ld_heatmap(
            np.eye(2), snp_ids=["a", "b"], display_names=names
        )


@pytest.mark.parametrize("ids", [{"a", "b"}, frozenset("ab"), {"a": 0, "b": 1}])
def test_both_heatmaps_reject_unordered_ids_before_conversion(ids):
    matrix = pd.DataFrame(np.eye(2))
    with pytest.raises(ValidationError, match="snp_ids.*ordered"):
        LDHeatmapInput(matrix=matrix, snp_ids=ids)
    with pytest.raises(ValidationError, match="snp_ids.*ordered"):
        LDHeatmapPlotter().plot_ld_heatmap(matrix, snp_ids=ids)


def test_heatmap_rejects_mismatched_snp_labels(small_ld_matrix):
    matrix = small_ld_matrix.rename(columns={"rs1": "unknown"})
    with pytest.raises(ValidationError):
        LDHeatmapPlotter().plot_ld_heatmap(matrix)


@pytest.mark.parametrize(
    "ids",
    [["a", "a"], ["a", None], ["a", ""], [1, "1"], "ab", [["a"], ["b"]], {"a", "b"}],
)
def test_positional_matrix_needs_distinct_nonempty_ids(ids):
    with pytest.raises(ValidationError, match="snp_ids"):
        LDHeatmapPlotter().plot_ld_heatmap(np.eye(2), snp_ids=ids)


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("axis", ["index", "columns"])
@pytest.mark.parametrize("ids", [["rs1", "rs2", "rs3"], ["2", "0", "1"]])
def test_explicit_ids_must_agree_with_a_single_labelled_axis(
    small_ld_matrix, axis, backend, ids
):
    matrix = pd.DataFrame(small_ld_matrix.to_numpy()).set_axis(ids, axis=axis)
    plotter = LDHeatmapPlotter(backend=backend)
    with pytest.raises(ValidationError, match="snp_ids.*order"):
        plotter.plot_ld_heatmap(matrix, ["0", "1", "2"])
    fig = plotter.plot_ld_heatmap(matrix, ids)
    probe = PROBES[backend]
    assert probe.xticks(fig)[1] == probe.ytick_labels(fig) == ids
    assert [v for _, _, v in probe.ld_cells(fig)] == [1, 0.8, 1, 0.5, 0.6, 1]


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_heatmap_keeps_default_row_numbers_without_explicit_ids(
    small_ld_matrix, backend
):
    matrix = small_ld_matrix.reset_index(drop=True)
    labels = ["0", "1", "2"]
    fig = LDHeatmapPlotter(backend=backend).plot_ld_heatmap(matrix)
    probe = PROBES[backend]
    assert probe.xticks(fig)[1] == probe.ytick_labels(fig) == labels


def test_explicit_integer_labels_cannot_be_swapped_like_default_positions():
    labelled = pd.DataFrame(np.eye(2), index=[0, 1], columns=[0, 1])
    with pytest.raises(ValidationError, match="snp_ids.*order"):
        LDHeatmapPlotter().plot_ld_heatmap(labelled, ["1", "0"])


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_labelled_matrix_aligns_columns_before_applying_explicit_ids(
    small_ld_matrix, backend
):
    plotter = LDHeatmapPlotter(backend=backend)
    ids = list(small_ld_matrix.index)
    expected = PROBES[backend].ld_cells(plotter.plot_ld_heatmap(small_ld_matrix))
    actual = PROBES[backend].ld_cells(
        plotter.plot_ld_heatmap(small_ld_matrix.iloc[:, ::-1], ids)
    )
    assert actual == expected
