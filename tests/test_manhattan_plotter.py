"""Tests for ManhattanPlotter class."""

import numpy as np
import pandas as pd
import pytest

from pylocuszoom import GenomeWideConfig, GenomeWideStyle
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.exceptions import ValidationError
from pylocuszoom.manhattan_plotter import ManhattanPlotter
from tests.figure_probes import PROBES


class TestManhattanPlotter:
    """Tests for the ManhattanPlotter class."""

    @pytest.mark.parametrize("column", ["group", "p_value"])
    def test_categorical_manhattan_requires_one_column_per_role(self, column):
        frame = pd.DataFrame([["A", 0.1, 0.2]], columns=["group", "p_value", column])
        with pytest.raises(ValidationError, match=column):
            ManhattanPlotter().plot_manhattan(frame, category_col="group")

    @pytest.fixture
    def canine_manhattan_plotter(self):
        """Create a ManhattanPlotter instance."""
        return ManhattanPlotter(species="canine")

    @pytest.fixture
    def manhattan_chrom_df(self):
        """Create sample GWAS data."""
        return pd.DataFrame(
            {
                "chr": [1, 1, 2, 2, 3],
                "pos": [1000, 2000, 1000, 2000, 1000],
                "p_value": [0.01, 0.001, 0.0001, 0.05, 1e-8],
            }
        )

    def test_plot_manhattan_draws_one_panel_ticked_by_chromosome(
        self, canine_manhattan_plotter, manhattan_chrom_df
    ):
        """Draw a single genome-wide panel whose x ticks name the chromosomes."""
        fig = canine_manhattan_plotter.plot_manhattan(manhattan_chrom_df)

        (ax,) = fig.get_axes()
        assert [tick.get_text() for tick in ax.get_xticklabels()] == ["1", "2", "3"]
        assert ax.get_xlabel() == "Chromosome"

    def test_plot_qq_draws_one_panel_of_expected_against_observed(
        self, canine_manhattan_plotter, manhattan_chrom_df
    ):
        """Draw a single QQ panel plotting observed against expected quantiles."""
        fig = canine_manhattan_plotter.plot_qq(manhattan_chrom_df)

        (ax,) = fig.get_axes()
        assert ax.get_xlabel() == "Expected $-\\log_{10}(p)$"
        assert ax.get_ylabel() == "Observed $-\\log_{10}(p)$"

    def test_plot_manhattan_qq_draws_both_panels(
        self, canine_manhattan_plotter, manhattan_chrom_df
    ):
        """Draw the Manhattan panel and the QQ panel side by side."""
        fig = canine_manhattan_plotter.plot_manhattan_qq(manhattan_chrom_df)

        manhattan_ax, qq_ax = fig.get_axes()
        assert manhattan_ax.get_title() == ""
        assert qq_ax.get_title().startswith("λ = ")

    def test_plot_manhattan_stacked_draws_one_panel_per_frame(
        self, canine_manhattan_plotter, manhattan_chrom_df
    ):
        """Draw one panel per frame, with the chromosome axis on the bottom one."""
        fig = canine_manhattan_plotter.plot_manhattan_stacked(
            [manhattan_chrom_df, manhattan_chrom_df]
        )

        top, bottom = fig.get_axes()
        assert top.get_xticklabels() == []
        assert [tick.get_text() for tick in bottom.get_xticklabels()] == ["1", "2", "3"]


class TestCategoricalManhattanRendersIntegerCategories:
    """Test categorical Manhattan with integer category columns."""

    def test_integer_categories_render_all_points(self):
        """Categorical Manhattan should render all points, not silently drop by type mismatch."""

        df = pd.DataFrame(
            {
                "cat": [1, 1, 2, 2, 3],
                "p_value": [0.01, 0.05, 0.1, 0.001, 0.5],
            }
        )
        plotter = ManhattanPlotter(species="human")
        fig = plotter.plot_manhattan(df, category_col="cat")

        ax = fig.axes[0]
        total_points = sum(len(coll.get_offsets()) for coll in ax.collections)
        assert total_points == 5, f"Expected 5 points rendered, got {total_points}"


class TestConstructorThresholdIsTheDefault:
    """The constructor's genomewide_threshold reaches every plot method."""

    @staticmethod
    def _gwas():
        return pd.DataFrame(
            {
                "chr": [1, 1, 2, 2],
                "pos": [1_000_000, 2_000_000, 1_000_000, 2_000_000],
                "p_value": [1e-9, 0.01, 1e-6, 0.5],
            }
        )

    def test_plot_manhattan_uses_the_constructor_threshold(self):
        fig = ManhattanPlotter(genomewide_threshold=1e-3).plot_manhattan(self._gwas())

        assert PROBES["matplotlib"].hline_levels(fig) == pytest.approx([3.0])

    def test_plot_manhattan_stacked_uses_the_constructor_threshold(self):
        plotter = ManhattanPlotter(genomewide_threshold=1e-3)
        fig = plotter.plot_manhattan_stacked([self._gwas(), self._gwas()])

        assert PROBES["matplotlib"].hline_levels(fig) == pytest.approx([3.0, 3.0])

    def test_plot_manhattan_qq_uses_the_constructor_threshold(self):
        fig = ManhattanPlotter(genomewide_threshold=1e-3).plot_manhattan_qq(
            self._gwas()
        )

        assert any(
            y == pytest.approx(3.0) for y in PROBES["matplotlib"].hline_levels(fig)
        )

    def test_categorical_manhattan_uses_the_constructor_threshold(self):
        df = self._gwas().assign(category=["a", "a", "b", "b"])
        fig = ManhattanPlotter(genomewide_threshold=1e-3).plot_manhattan(
            df, category_col="category"
        )

        assert PROBES["matplotlib"].hline_levels(fig) == pytest.approx([3.0])

    def test_explicit_argument_beats_the_constructor(self):
        fig = ManhattanPlotter(genomewide_threshold=1e-3).plot_manhattan(
            self._gwas(), significance_threshold=1e-6
        )

        assert PROBES["matplotlib"].hline_levels(fig) == pytest.approx([6.0])

    def test_explicit_none_still_draws_no_line(self):
        fig = ManhattanPlotter(genomewide_threshold=1e-3).plot_manhattan(
            self._gwas(), significance_threshold=None
        )

        assert PROBES["matplotlib"].hline_levels(fig) == []

    def test_default_construction_keeps_the_5e_8_line(self):
        fig = ManhattanPlotter().plot_manhattan(self._gwas())

        assert PROBES["matplotlib"].hline_levels(fig) == pytest.approx(
            [-np.log10(5e-8)]
        )


class TestManhattanSingleChromosome:
    """Test Manhattan plot with single chromosome data."""

    def test_manhattan_single_chromosome_succeeds(self, manhattan_plotter):
        """Manhattan plot with only one chromosome should work."""
        df = pd.DataFrame(
            {
                "chr": ["1"] * 10,
                "pos": list(range(1000000, 11000000, 1000000)),
                "p_value": [
                    1e-8,
                    0.05,
                    0.01,
                    1e-6,
                    0.1,
                    0.001,
                    1e-10,
                    0.5,
                    0.005,
                    1e-3,
                ],
            }
        )

        fig = manhattan_plotter.plot_manhattan(df)

        assert fig is not None
        # Verify x-axis has chromosome label
        ax = fig.axes[0]
        tick_labels = [t.get_text() for t in ax.get_xticklabels()]
        assert "1" in tick_labels


class TestManhattanStackedValidation:
    """Test validation in stacked Manhattan plots."""

    @pytest.fixture
    def sample_df(self):
        """Sample GWAS DataFrame."""
        return pd.DataFrame(
            {
                "chr": ["1", "1", "2", "2"],
                "pos": [1000000, 2000000, 1500000, 3000000],
                "p_value": [1e-8, 0.05, 0.01, 1e-6],
            }
        )

    def test_manhattan_stacked_empty_list_raises(self, manhattan_plotter):
        """Empty list of GWAS DataFrames should raise ValueError."""
        with pytest.raises(ValueError, match="At least one GWAS DataFrame"):
            manhattan_plotter.plot_manhattan_stacked([])

    def test_manhattan_stacked_mismatched_panel_labels_raises(
        self, manhattan_plotter, sample_df
    ):
        """Mismatched panel_labels length should raise ValueError."""
        gwas_dfs = [sample_df, sample_df.copy()]
        panel_labels = ["Only One"]

        with pytest.raises(ValueError, match="panel_labels"):
            manhattan_plotter.plot_manhattan_stacked(
                gwas_dfs,
                panel_labels=panel_labels,
            )


class TestManhattanQQStackedValidation:
    """Test validation in stacked Manhattan+QQ plots."""

    def test_manhattan_qq_stacked_empty_list_raises(self, manhattan_plotter):
        """Empty list of GWAS DataFrames should raise ValueError."""
        with pytest.raises(ValueError, match="At least one GWAS DataFrame"):
            manhattan_plotter.plot_manhattan_qq_stacked([])

    def test_manhattan_qq_stacked_rejects_label_mismatch(
        self, manhattan_plotter, manhattan_gwas_df
    ):
        """It drew one label for two frames; plot_manhattan_stacked raised."""
        with pytest.raises(ValidationError, match="panel_labels length"):
            manhattan_plotter.plot_manhattan_qq_stacked(
                [manhattan_gwas_df, manhattan_gwas_df], panel_labels=["A"]
            )


class TestEmptyManhattanInput:
    """Empty input has no axis limits to compute."""

    def test_manhattan_with_empty_df_raises(self):
        """An empty frame is rejected at the boundary, before any layout."""
        plotter = ManhattanPlotter(species="human")
        empty_df = pd.DataFrame(columns=["chr", "pos", "p_value"])

        with pytest.raises(ValidationError, match="empty"):
            plotter.plot_manhattan(empty_df)


class TestGenomeWideBoundary:
    """The genome-wide families validate each frame before laying it out."""

    @pytest.fixture
    def plotter(self):
        return ManhattanPlotter(species="human")

    @pytest.fixture
    def manhattan_chrom_df(self):
        return pd.DataFrame(
            {
                "chr": ["1", "1", "2", "2"],
                "pos": [100, 200, 100, 200],
                "p_value": [0.5, 1e-9, 0.1, 1e-4],
            }
        )

    def test_missing_chrom_column_is_a_validation_error(self, plotter):
        df = pd.DataFrame({"pos": [1, 2], "p_value": [0.5, 0.1]})
        with pytest.raises(ValidationError, match="chr"):
            plotter.plot_manhattan(df)

    def test_configured_column_names_are_the_ones_required(self, plotter):
        df = pd.DataFrame({"CHR": ["1", "1"], "BP": [1, 2], "P": [0.5, 0.1]})
        config = GenomeWideConfig(chrom_col="CHR", pos_col="BP", p_col="P")
        with pytest.raises(ValidationError, match="chr"):
            plotter.plot_manhattan(df)
        plotter.plot_manhattan(df, config=config)

    def test_empty_frame_is_a_validation_error(self, plotter):
        df = pd.DataFrame({"chr": [], "pos": [], "p_value": []})
        with pytest.raises(ValidationError, match="empty"):
            plotter.plot_manhattan_qq(df)

    def test_every_stacked_frame_is_checked(self, plotter, manhattan_chrom_df):
        bad = manhattan_chrom_df.drop(columns=["pos"])
        with pytest.raises(ValidationError, match="pos"):
            plotter.plot_manhattan_stacked([manhattan_chrom_df, bad])

    @pytest.mark.parametrize(
        ("positions", "fault"),
        [
            ([100, 0], "Column 'pos': 1 values < 1"),
            ([100, -5], "Column 'pos': 1 values < 1"),
            ([100.9, 0.5], "Column 'pos': 1 values < 1"),
            ([100, np.nan], "Column 'pos' has 1 null values"),
            (["100", "200"], "Column 'pos' must be numeric"),
        ],
    )
    def test_position_below_one_null_or_non_numeric_is_a_validation_error(
        self, plotter, positions, fault
    ):
        df = pd.DataFrame({"chr": ["1", "2"], "pos": positions, "p_value": [1e-5, 0.1]})
        with pytest.raises(ValidationError, match=fault):
            plotter.plot_manhattan(df, style=GenomeWideStyle(chrom_gap=0))

    def test_position_fault_names_the_configured_column(self, plotter):
        df = pd.DataFrame({"CHR": ["1", "2"], "BP": [100, 0], "P": [0.5, 0.1]})
        config = GenomeWideConfig(chrom_col="CHR", pos_col="BP", p_col="P")
        with pytest.raises(ValidationError, match="Column 'BP': 1 values < 1"):
            plotter.plot_manhattan(df, config=config)

    @pytest.mark.parametrize(
        "positions",
        [
            [100.5, 101],
            [np.inf, 101],
            [True, True],
            [2**63, 101],
            pd.Series([100, pd.NA], dtype="Int64"),
        ],
    )
    def test_positions_are_one_based_finite_integers(self, plotter, positions):
        frame = pd.DataFrame({"chr": [1, 2], "BP": positions, "p_value": 0.1})
        with pytest.raises(ValidationError, match="BP"):
            plotter.plot_manhattan(frame, config=GenomeWideConfig(pos_col="BP"))

    @pytest.mark.parametrize("end,gap", [(2**53 - 1, 0), (10, 2**53 - 1)])
    def test_stacked_positions_must_remain_exact_after_offsets(self, plotter, end, gap):
        first = pd.DataFrame({"chr": [1], "pos": [end], "p_value": [0.1]})
        last = pd.DataFrame({"chr": 2, "pos": [1, 2], "p_value": [0.2, 0.3]})
        with pytest.raises(ValidationError, match="cumulative position"):
            plotter.plot_manhattan_stacked(
                [first, last], style=GenomeWideStyle(chrom_gap=gap)
            )

    def test_single_point_padding_rejects_an_unrepresentable_gap(self, plotter):
        frame = pd.DataFrame({"chr": [1], "pos": [10], "p_value": [0.1]})
        with pytest.raises(ValidationError, match="chrom_gap"):
            plotter.plot_manhattan(frame, style=GenomeWideStyle(chrom_gap=10**400))

    def test_all_invalid_p_values_name_the_configured_column(self, plotter):
        df = pd.DataFrame({"CHR": ["1", "2"], "BP": [100, 200], "P": [np.nan, 1.5]})
        config = GenomeWideConfig(chrom_col="CHR", pos_col="BP", p_col="P")
        with pytest.raises(
            ValidationError, match="All rows have invalid p-values in column 'P' "
        ):
            plotter.plot_manhattan(df, config=config)

    def test_a_position_column_named_neglog10p_keeps_its_values(self, plotter):
        """The transformed p-value column never overwrites a caller's column."""
        df = pd.DataFrame(
            {"chr": ["1", "2"], "neglog10p": [100, 50], "p_value": [1e-5, 1e-6]}
        )
        fig = plotter.plot_manhattan(
            df,
            config=GenomeWideConfig(pos_col="neglog10p"),
            style=GenomeWideStyle(chrom_gap=0),
        )

        x = sorted(x for coll in fig.axes[0].collections for x, _ in coll.get_offsets())
        assert x == [100, 150]

    def test_every_stacked_frame_has_its_positions_checked(
        self, plotter, manhattan_chrom_df
    ):
        bad = manhattan_chrom_df.assign(pos=[100, 200, 0, 200])
        with pytest.raises(ValidationError, match="Column 'pos': 1 values < 1"):
            plotter.plot_manhattan_stacked([manhattan_chrom_df, bad])

    @pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
    @pytest.mark.parametrize("position", [0, np.nan, np.inf, 100.75])
    def test_position_on_a_row_dropped_for_its_p_value_is_not_checked(
        self, backend, position
    ):
        df = pd.DataFrame(
            {
                "chr": ["1", "2", "2"],
                "pos": [100, 50, position],
                "p_value": [1e-5, 1e-6, np.nan],
            }
        )
        fig = ManhattanPlotter(species="human", backend=backend).plot_manhattan(
            df, style=GenomeWideStyle(chrom_gap=0)
        )
        x = [x for x, _ in PROBES[backend].marker_points(fig)]
        assert x == [100, 150]

    def test_options_are_keyword_only(self, plotter, manhattan_chrom_df):
        with pytest.raises(TypeError):
            plotter.plot_manhattan(manhattan_chrom_df, GenomeWideConfig())

    def test_genomewide_config_is_exported(self):
        import pylocuszoom

        assert "GenomeWideConfig" in pylocuszoom.__all__
        assert pylocuszoom.GenomeWideConfig is GenomeWideConfig


class TestGenomewideResolvedColumns:
    @pytest.mark.parametrize("order", [None, ["B"]])
    @pytest.mark.parametrize("dtype", ["object", "category"])
    def test_categorical_plot_renders_every_retained_row(self, order, dtype):
        df = pd.DataFrame(
            {"category": ["A", "B", None, np.nan], "p_value": [0.1, 0.01, 1e-20, 1e-30]}
        )
        df["category"] = df["category"].astype(dtype)
        fig = ManhattanPlotter().plot_manhattan(
            df, category_col="category", category_order=order
        )
        axis = fig.axes[0]
        points = np.concatenate(
            [collection.get_offsets() for collection in axis.collections]
        )
        assert len(points) == 4
        assert sorted(points[:, 1]) == [1, 2, 20, 30]
        labels = [label.get_text() for label in axis.get_xticklabels()]
        assert set(labels) == {"A", "B", "Uncategorised"}
        if order is not None:
            assert labels[0] == "B"

    @pytest.mark.parametrize("ordered", [False, True])
    def test_pandas_categorical_groups_render_at_their_labelled_positions(
        self, ordered
    ):
        df = pd.DataFrame(
            {
                "category": pd.Categorical(
                    ["A", "B", "A"], categories=["B", "A"], ordered=ordered
                ),
                "p_value": [0.1, 0.01, 0.001],
            }
        )
        fig = ManhattanPlotter().plot_manhattan(
            df, category_col="category", category_order=["B"]
        )
        axis = fig.axes[0]
        points = np.concatenate(
            [collection.get_offsets() for collection in axis.collections]
        )
        assert [label.get_text() for label in axis.get_xticklabels()] == ["B", "A"]
        assert sorted(zip(np.rint(points[:, 0]), points[:, 1])) == [
            (0, 2),
            (1, 1),
            (1, 3),
        ]
