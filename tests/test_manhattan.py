"""Tests for Manhattan plot functionality."""

import numpy as np
import pandas as pd
import pytest
from hypothesis import given
from hypothesis import strategies as st

from pylocuszoom import GenomeWideConfig, GenomeWideStyle
from pylocuszoom.exceptions import ValidationError
from pylocuszoom.manhattan import (
    GenomeLayout,
    prepare_categorical_data,
    prepare_genomewide_frames,
)
from pylocuszoom.manhattan_plotter import ManhattanPlotter


class TestChromosomeOrdering:
    """Tests for chromosome order handling."""

    def test_canine_chromosome_order_includes_autosomes(self):
        """Canine order should have 38 autosomes."""
        from pylocuszoom.manhattan import get_chromosome_order

        order = get_chromosome_order(species="canine")
        autosomes = [str(i) for i in range(1, 39)]
        for chrom in autosomes:
            assert chrom in order, f"Missing autosome {chrom}"

    def test_canine_chromosome_order_includes_sex_and_mt(self):
        """Canine order should include X, Y, MT."""
        from pylocuszoom.manhattan import get_chromosome_order

        order = get_chromosome_order(species="canine")
        assert "X" in order
        assert "Y" in order
        assert "MT" in order

    def test_feline_chromosome_order_uses_letter_format(self):
        """Feline chromosomes use A1-E3 format."""
        from pylocuszoom.manhattan import get_chromosome_order

        order = get_chromosome_order(species="feline")
        assert "A1" in order
        assert "B4" in order
        assert "E3" in order
        assert "X" in order
        assert "Y" in order
        assert "MT" in order

    def test_human_chromosome_order_has_22_autosomes(self):
        """Human order should have 22 autosomes."""
        from pylocuszoom.manhattan import get_chromosome_order

        order = get_chromosome_order(species="human")
        autosomes = [str(i) for i in range(1, 23)]
        for chrom in autosomes:
            assert chrom in order

    def test_custom_order_overrides_species(self):
        """Custom order should be used when provided."""
        from pylocuszoom.manhattan import get_chromosome_order

        custom = ["chrA", "chrB", "chrC"]
        order = get_chromosome_order(species="canine", custom_order=custom)
        assert order == custom

    def test_species_without_order_raises_error(self):
        """A species with no built-in order and no custom order should raise."""
        from pylocuszoom.manhattan import get_chromosome_order

        with pytest.raises(ValueError, match="No built-in chromosome order"):
            get_chromosome_order(species="unknown")

    def test_no_species_or_custom_raises_error(self):
        """Must provide either species or custom_order."""
        from pylocuszoom.manhattan import get_chromosome_order

        with pytest.raises(ValidationError, match="No chromosome order"):
            get_chromosome_order()

    def test_dog_alias_works(self):
        """'dog' should be an alias for 'canine'."""
        from pylocuszoom.manhattan import get_chromosome_order

        order = get_chromosome_order(species="dog")
        assert "1" in order
        assert "38" in order
        assert "X" in order

    def test_cat_alias_works(self):
        """'cat' should be an alias for 'feline'."""
        from pylocuszoom.manhattan import get_chromosome_order

        order = get_chromosome_order(species="cat")
        assert "A1" in order
        assert "E3" in order


class TestChromosomeColors:
    """Tests for chromosome color assignment."""

    def test_returns_correct_number_of_colors(self):
        """Should return exactly n colors."""
        from pylocuszoom.manhattan import get_chromosome_colors

        colors = get_chromosome_colors(10)
        assert len(colors) == 10

    def test_colors_are_hex_strings(self):
        """Colors should be hex strings."""
        from pylocuszoom.manhattan import get_chromosome_colors

        colors = get_chromosome_colors(5)
        for color in colors:
            assert color.startswith("#")
            assert len(color) == 7  # #RRGGBB format

    def test_colors_cycle_for_large_n(self):
        """Should handle more chromosomes than palette size."""
        from pylocuszoom.manhattan import get_chromosome_colors

        # Request more colors than typical palette size
        colors = get_chromosome_colors(100)
        assert len(colors) == 100


class TestPrepareManhattanData:
    """Tests for Manhattan data preparation."""

    @pytest.fixture
    def manhattan_snp_df(self):
        """Five variants across three chromosomes, with SNP IDs."""
        return pd.DataFrame(
            {
                "chr": ["1", "1", "2", "2", "X"],
                "pos": [1000, 2000, 1500, 3000, 500],
                "p_value": [0.05, 1e-8, 0.01, 1e-10, 0.001],
                "snp": ["rs1", "rs2", "rs3", "rs4", "rs5"],
            }
        )

    def test_adds_neglog10p_column(self, manhattan_snp_df):
        """Should compute -log10(p) for plotting."""
        result = prepare_genomewide_frames(
            [manhattan_snp_df], GenomeWideConfig(), species="human"
        )[0].frame
        assert "neglog10p" in result.columns
        # Check calculation for first row
        expected = -np.log10(0.05)
        assert np.isclose(result["neglog10p"].iloc[0], expected, rtol=0.01)

    def test_cumulative_order_keeps_ids_aligned_at_ties(self):
        frame = pd.DataFrame(
            {
                "chr": [2, 1, 2, 1],
                "pos": [5, 10, 5, 2],
                "rs": ["first", "a", "second", "b"],
                "p_value": 0.2,
            }
        )
        (prepared,) = prepare_genomewide_frames(
            [frame], GenomeWideConfig(), species="human", rs_col="rs"
        )
        assert prepared.frame[prepared.x_col].tolist() == [2, 10, 1_000_015, 1_000_015]
        assert prepared.frame["rs"].tolist() == ["b", "a", "first", "second"]

    def test_ticks_average_all_shifted_points_across_unequal_frames(self):
        first = pd.DataFrame({"chr": [1, 2], "pos": [1, 2], "p_value": 0.1})
        second = pd.DataFrame({"chr": [2, 2], "pos": [1, 1], "p_value": 0.2})
        prepared = prepare_genomewide_frames(
            [first, second],
            GenomeWideConfig(),
            species="human",
            style=GenomeWideStyle(chrom_gap=0),
        )
        # Chromosome 2 has points at 3, 2 and 2 on the shared axis.
        assert prepared[0].layout.tick_positions == [1, 7 / 3]

    def test_a_large_chromosome_total_cannot_wrap_the_tick(self):
        high = 2**53 - 1
        frame = pd.DataFrame(
            {"chr": 1, "pos": [high - 1] + [high] * 2047, "p_value": 0.2}
        )
        (prepared,) = prepare_genomewide_frames(
            [frame], GenomeWideConfig(), species="human"
        )
        assert prepared.layout.tick_positions == [high]
        left, right = prepared.layout.x_limits
        assert left < high - 1 < high < right

    def test_carries_chrom_centers_in_layout(self, manhattan_snp_df):
        """Should store chromosome center positions for axis labels."""
        centers = prepare_genomewide_frames(
            [manhattan_snp_df], GenomeWideConfig(), species="human"
        )[0].layout.centers
        assert "1" in centers
        assert "2" in centers

    def test_frames_share_one_layout(self):
        """Frames prepared together place a variant at the same x."""
        first = pd.DataFrame(
            {
                "chr": [1, 1, 2],
                "pos": [1000, 9_000_000, 5000],
                "p_value": [0.1, 0.2, 0.3],
            }
        )
        second = pd.DataFrame(
            {
                "chr": [1, 1, 2],
                "pos": [1000, 2_000_000, 5000],
                "p_value": [0.4, 0.5, 0.6],
            }
        )

        prepared_first, prepared_second = prepare_genomewide_frames(
            [first, second], GenomeWideConfig(), species="human"
        )

        assert prepared_first.layout is prepared_second.layout
        first_frame, second_frame = prepared_first.frame, prepared_second.frame
        chr2_first = first_frame.loc[first_frame["chr"] == "2"]
        chr2_second = second_frame.loc[second_frame["chr"] == "2"]
        assert (
            chr2_first["_cumulative_pos"].iloc[0]
            == chr2_second["_cumulative_pos"].iloc[0]
        )

    def test_handles_integer_chromosomes(self):
        """Should handle int chromosome column."""
        df = pd.DataFrame(
            {
                "chr": [1, 1, 2],  # ints, not strings
                "pos": [1000, 2000, 1500],
                "p_value": [0.05, 0.01, 0.001],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame
        assert len(result) == 3

    def test_handles_unknown_chromosomes(self):
        """Unknown chromosomes should be appended at end."""
        df = pd.DataFrame(
            {
                "chr": ["1", "UNKNOWN"],
                "pos": [1000, 500],
                "p_value": [0.05, 0.01],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame
        # Unknown chromosome should have larger cumulative position
        chrom1_pos = result[result["chr"] == "1"]["_cumulative_pos"].iloc[0]
        unknown_pos = result[result["chr"] == "UNKNOWN"]["_cumulative_pos"].iloc[0]
        assert unknown_pos > chrom1_pos


class TestCumulativePositionVectorization:
    """Tests for vectorized cumulative position calculation."""

    def test_cumulative_positions_correct_across_chromosomes(self):
        """Chromosome 2 positions should be offset by chromosome 1 max + 1Mb gap."""
        df = pd.DataFrame(
            {
                "chr": ["1", "1", "2", "2"],
                "pos": [1000, 5000, 2000, 3000],
                "p_value": [0.05, 0.01, 0.001, 1e-8],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame

        # Chromosome 1 offset is 0
        chrom1 = result[result["chr"] == "1"].sort_values("pos")
        assert chrom1["_cumulative_pos"].iloc[0] == 1000
        assert chrom1["_cumulative_pos"].iloc[1] == 5000

        # Chromosome 2 offset = max(chrom1 pos) + 1_000_000 = 5000 + 1_000_000 = 1_005_000
        chrom2 = result[result["chr"] == "2"].sort_values("pos")
        expected_offset = 5000 + 1_000_000
        assert chrom2["_cumulative_pos"].iloc[0] == expected_offset + 2000
        assert chrom2["_cumulative_pos"].iloc[1] == expected_offset + 3000

    def test_no_nan_in_cumulative_pos(self):
        """Cumulative positions should never contain NaN when chromosomes exist in data."""
        df = pd.DataFrame(
            {
                "chr": ["1", "2", "3", "X"],
                "pos": [1000, 2000, 3000, 4000],
                "p_value": [0.05, 0.01, 0.001, 1e-8],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame
        assert not result["_cumulative_pos"].isna().any(), (
            "Found NaN in _cumulative_pos"
        )


class TestPrepareCategoricalData:
    """Tests for categorical (PheWAS-style) Manhattan data."""

    @pytest.fixture
    def sample_categorical_df(self):
        """Create sample categorical data."""
        return pd.DataFrame(
            {
                "phenotype": ["Height", "Weight", "BMI", "Height"],
                "p_value": [0.05, 1e-8, 0.01, 1e-10],
            }
        )

    def test_adds_neglog10p(self, sample_categorical_df):
        """Should compute -log10(p)."""
        from pylocuszoom.manhattan import prepare_categorical_data

        result = prepare_categorical_data(
            sample_categorical_df, category_col="phenotype"
        ).frame
        assert "neglog10p" in result.columns

    def test_adds_x_position(self, sample_categorical_df):
        """Should compute x positions for categories."""
        from pylocuszoom.manhattan import prepare_categorical_data

        result = prepare_categorical_data(
            sample_categorical_df, category_col="phenotype"
        ).frame
        assert "_x_pos" in result.columns

    def test_validates_category_column(self):
        """Should raise on missing category column."""
        from pylocuszoom.manhattan import prepare_categorical_data

        df = pd.DataFrame({"p_value": [0.05]})
        with pytest.raises(
            ValidationError, match="category_col='missing' names no column"
        ):
            prepare_categorical_data(df, category_col="missing")

    def test_respects_custom_category_order(self, sample_categorical_df):
        """Custom order should be used."""
        from pylocuszoom.manhattan import prepare_categorical_data

        result = prepare_categorical_data(
            sample_categorical_df,
            category_col="phenotype",
            category_order=["BMI", "Weight", "Height"],
        )
        assert result.layout.order == ("BMI", "Weight", "Height")


# =============================================================================
# Property-Based Tests (Hypothesis)
# =============================================================================


class TestManhattanProperties:
    """Multi-chromosome rendering, one deterministic frame per entry point."""

    def test_manhattan_renders_multichrom_data(self, manhattan_gwas_df):
        """Every chromosome in the frame gets its own tick on the genome axis."""
        plotter = ManhattanPlotter(species="canine")

        fig = plotter.plot_manhattan(
            manhattan_gwas_df,
            config=GenomeWideConfig(chrom_col="chr", pos_col="pos", p_col="p_value"),
        )

        labels = [t.get_text() for t in fig.get_axes()[0].get_xticklabels()]
        assert labels == ["1", "2", "3"]

    def test_manhattan_qq_renders(self, manhattan_gwas_df):
        """The combined entry point lays the QQ panel out beside the Manhattan one."""
        plotter = ManhattanPlotter(species="canine")

        fig = plotter.plot_manhattan_qq(
            manhattan_gwas_df,
            config=GenomeWideConfig(chrom_col="chr", pos_col="pos", p_col="p_value"),
        )

        assert len(fig.get_axes()) == 2


class TestInvalidPValueFiltering:
    """Tests that invalid p-values are dropped, not plotted as ultra-significant."""

    def test_negative_p_values_dropped(self):
        """Negative p-values should be dropped from Manhattan data."""
        df = pd.DataFrame(
            {
                "chr": ["1", "1", "1"],
                "pos": [100, 200, 300],
                "p_value": [0.5, -0.1, 0.01],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame
        assert len(result) == 2
        assert set(result["pos"].tolist()) == {100, 300}
        assert (result["neglog10p"] < 300).all()

    def test_nan_p_values_dropped(self):
        """NaN p-values should be dropped from Manhattan data."""
        df = pd.DataFrame(
            {
                "chr": ["1", "1", "1"],
                "pos": [100, 200, 300],
                "p_value": [0.5, float("nan"), 0.01],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame
        assert len(result) == 2
        assert set(result["pos"].tolist()) == {100, 300}

    def test_p_values_greater_than_one_dropped(self):
        """P-values > 1 should be dropped from Manhattan data."""
        df = pd.DataFrame(
            {
                "chr": ["1", "1", "1"],
                "pos": [100, 200, 300],
                "p_value": [0.5, 1.5, 0.01],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame
        assert len(result) == 2
        assert set(result["pos"].tolist()) == {100, 300}

    def test_categorical_negative_p_values_dropped(self):
        """Negative p-values should be dropped from categorical Manhattan data."""
        from pylocuszoom.manhattan import prepare_categorical_data

        df = pd.DataFrame(
            {
                "category": ["A", "A", "B"],
                "p_value": [0.5, -0.1, 0.01],
            }
        )
        result = prepare_categorical_data(df, category_col="category").frame
        assert len(result) == 2
        assert set(result["p_value"].tolist()) == {0.5, 0.01}

    def test_zero_p_value_not_dropped(self):
        """P-value of exactly 0 should not be dropped by the validity filter."""
        df = pd.DataFrame(
            {
                "chr": ["1"],
                "pos": [100],
                "p_value": [0.0],
            }
        )
        result = prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
            0
        ].frame
        # 0 passes the [0, 1] filter; -log10(clip(0, lower=1e-300)) = 300.0
        assert len(result) == 1
        assert result["neglog10p"].iloc[0] == pytest.approx(300.0)

    def test_all_invalid_p_values_raises(self):
        """All-invalid p-values should raise ValueError, not produce a blank plot."""
        df = pd.DataFrame(
            {
                "chr": ["1", "1", "1"],
                "pos": [100, 200, 300],
                "p_value": [float("nan"), -0.1, 1.5],
            }
        )
        with pytest.raises(ValueError, match="All rows have invalid p-values"):
            prepare_genomewide_frames([df], GenomeWideConfig(), species="human")

    def test_all_invalid_categorical_p_values_raises(self):
        """All-invalid p-values in categorical data should raise ValueError."""
        from pylocuszoom.manhattan import prepare_categorical_data

        df = pd.DataFrame(
            {
                "category": ["A", "B"],
                "p_value": [float("nan"), -0.5],
            }
        )
        with pytest.raises(ValueError, match="All rows have invalid p-values"):
            prepare_categorical_data(df, category_col="category")


class TestPrepareCategoricalDataIntegerCategories:
    """Tests that categorical Manhattan works with non-string categories."""

    def test_integer_categories_produce_points(self):
        """Integer category column should still produce scatter points."""
        from pylocuszoom.manhattan import prepare_categorical_data

        df = pd.DataFrame(
            {
                "cat": [1, 1, 2, 2, 3],
                "p_value": [0.01, 0.05, 0.1, 0.001, 0.5],
            }
        )
        result = prepare_categorical_data(df, category_col="cat").frame
        assert len(result) == 5
        assert "neglog10p" in result.columns


class TestCategoricalManhattanNaNHandling:
    """Categorical Manhattan prep orders NaN and mixed-type categories.

    It once sorted the raw category values, and sorted() raises TypeError on
    NaN or on str mixed with int.
    """

    def test_categorical_manhattan_handles_nan_categories(self):
        """prepare_categorical_data should handle NaN values in category column."""
        df = pd.DataFrame(
            {
                "phenotype": ["A", "B", None, "C", np.nan],
                "p_value": [0.001, 0.01, 0.1, 0.05, 0.02],
            }
        )

        try:
            result = prepare_categorical_data(
                df, category_col="phenotype", p_col="p_value"
            ).frame
        except TypeError as e:
            pytest.fail(f"prepare_categorical_data raised TypeError on NaN values: {e}")

        # Should have valid output
        assert "_cat_idx" in result.columns
        assert "neglog10p" in result.columns

    def test_categorical_manhattan_handles_mixed_types(self):
        """prepare_categorical_data should handle mixed types in category column."""
        df = pd.DataFrame(
            {
                "category": ["A", 1, "B", 2, "C"],  # Mixed str and int
                "p_value": [0.001, 0.01, 0.1, 0.05, 0.02],
            }
        )

        result = prepare_categorical_data(
            df, category_col="category", p_col="p_value"
        ).frame

        assert len(result) == 5
        assert sorted(result["_cat_idx"]) == [0, 1, 2, 3, 4]


class TestChromosomeLayoutOrder:
    """Species chromosome codes lay out in genome order, not appended after."""

    def test_layout_matches_integer_chromosomes_to_ordered_labels(self):
        frame = pd.DataFrame({"chr": [1, "X", 2], "pos": [90, 40, 70]})
        layout = GenomeLayout.from_frames(
            [frame], chrom_col="chr", pos_col="pos", order=["2", "1", "X"], gap=0
        )
        assert layout.tick_labels == ["2", "1", "X"]
        assert layout.tick_positions == [70, 160, 200]

    @staticmethod
    def _tick_labels(species, chroms):
        from pylocuszoom.manhattan import prepare_genomewide_frames

        df = pd.DataFrame(
            {
                "chr": [c for c in chroms for _ in range(2)],
                "pos": [1000, 2000] * len(chroms),
                "p_value": [0.5, 0.01] * len(chroms),
            }
        )
        prepared = prepare_genomewide_frames([df], GenomeWideConfig(), species=species)
        return prepared[0].layout.tick_labels

    def test_feline_f1_and_f2_sit_between_e3_and_x(self):
        assert self._tick_labels("feline", ["X", "F2", "E3", "F1", "A1"]) == [
            "A1",
            "E3",
            "F1",
            "F2",
            "X",
        ]

    def test_canine_plink_sex_codes_sit_after_the_autosomes(self):
        assert self._tick_labels("canine", ["42", "41", "39", "40", "38", "2"]) == [
            "2",
            "38",
            "39",
            "41",
            "40",
            "42",
        ]

    def test_canine_x_and_plink_x_codes_are_adjacent(self):
        assert self._tick_labels("canine", ["MT", "41", "X", "39", "Y", "38"]) == [
            "38",
            "X",
            "39",
            "41",
            "Y",
            "MT",
        ]

    def test_canine_chr_prefixed_names_lay_out_in_species_order(self):
        """``chr10`` sits after ``chr2``, not between ``chr1`` and ``chr2``."""
        assert self._tick_labels("canine", ["chr10", "chr2", "chr1"]) == [
            "1",
            "2",
            "10",
        ]

    def test_float_chromosomes_lay_out_in_species_order(self):
        """A float column (pandas' reading of ints beside a NaN) is not '1.0'."""
        assert self._tick_labels("canine", [10.0, 2.0, 1.0]) == ["1", "2", "10"]

    def test_custom_order_is_normalised_like_the_data(self):
        from pylocuszoom.manhattan import prepare_genomewide_frames

        df = pd.DataFrame(
            {"chr": ["chr2", "chr1"], "pos": [1000, 1000], "p_value": [0.5, 0.01]}
        )
        config = GenomeWideConfig(custom_chrom_order=["chr2", "chr1"])

        prepared = prepare_genomewide_frames([df], config, species=None)

        assert prepared[0].layout.tick_labels == ["2", "1"]


_snp_rows = st.lists(
    st.tuples(
        st.sampled_from(["1", "2", "10", "X", "chr3"]),
        st.integers(min_value=1, max_value=5_000_000),
        st.floats(min_value=1e-300, max_value=1.0),
    ),
    min_size=1,
    max_size=40,
)


class TestGenomeLayoutProperties:
    """Invariants of the shared genome axis over any set of frames."""

    @staticmethod
    def _prepare(frames_rows):
        frames = [
            pd.DataFrame(rows, columns=["chr", "pos", "p_value"])
            for rows in frames_rows
        ]
        return prepare_genomewide_frames(frames, GenomeWideConfig(), species="canine")

    @staticmethod
    def _points(prepared):
        return pd.concat(
            p.frame[[p.group_col, "pos", p.x_col]].set_axis(["chr", "pos", "x"], axis=1)
            for p in prepared
        )

    @given(st.lists(_snp_rows, min_size=1, max_size=3))
    def test_every_point_lies_strictly_inside_the_x_limits(self, frames_rows):
        """A single SNP, or SNPs all at one position, still get an axis with width."""
        prepared = self._prepare(frames_rows)
        low, high = prepared[0].layout.x_limits

        x = self._points(prepared)["x"]
        assert low < x.min()
        assert x.max() < high

    @given(st.lists(_snp_rows, min_size=1, max_size=3))
    def test_chromosomes_occupy_disjoint_spans_in_layout_order(self, frames_rows):
        prepared = self._prepare(frames_rows)
        points = self._points(prepared)
        spans = points.groupby("chr")["x"].agg(["min", "max"])

        present = [c for c in prepared[0].layout.order if c in spans.index]
        assert set(present) == set(spans.index)
        for left, right in zip(present, present[1:]):
            assert spans.loc[left, "max"] < spans.loc[right, "min"]

    @given(st.lists(_snp_rows, min_size=2, max_size=3))
    def test_one_locus_lands_at_one_x_in_every_frame(self, frames_rows):
        points = self._points(self._prepare(frames_rows))

        assert (points.groupby(["chr", "pos"])["x"].nunique() == 1).all()
