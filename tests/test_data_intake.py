"""Contract tests for the shared plot-data intake policy."""

import numpy as np
import pandas as pd
import pytest
from hypothesis import given
from hypothesis import settings as hyp_settings

from pylocuszoom import (
    DisplayConfig,
    EqtlInput,
    GenomeWideConfig,
    ValidationError,
    prepare_eqtl_for_plotting,
    prepare_finemapping_for_plotting,
)
from pylocuszoom._data import prepare_pvalue_data
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.colors import LEAD_SNP_COLOR
from pylocuszoom.manhattan import prepare_categorical_data, prepare_genomewide_frames
from pylocuszoom.plotter import LocusZoomPlotter
from pylocuszoom.qq import prepare_qq_data
from tests.figure_probes import PROBES
from tests.strategies import gwas_dataframes

BAD_PVALUES = [1e-6, None, 0.0, -0.1, 1.5, 1e-320]


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.filterwarnings("error:.*complex.*")
def test_categorical_complex_pvalue_cannot_become_regional_lead(
    tiny_regional_gwas_df, backend
):
    frame = tiny_regional_gwas_df.assign(
        p_value=pd.Categorical([0.001 + 0.1j, 0.01, 0.1])
    )
    fig = LocusZoomPlotter(species=None, backend=backend).plot(
        frame,
        chrom=1,
        start=1_000_000,
        end=2_000_000,
        display=DisplayConfig(show_recombination=False, snp_labels=False),
    )
    probe = PROBES[backend]
    assert set(probe.marker_x(fig)) == {1_500_000, 1_900_000}
    assert list(probe.marker_x(fig, color=LEAD_SNP_COLOR)) == [1_500_000]


@pytest.mark.parametrize("family", ["regional", "genome-wide", "qq", "eqtl"])
@pytest.mark.filterwarnings("error")
def test_non_real_pvalues_do_not_contribute_real_heights(family):
    frame = pd.DataFrame({"p": [0.01 + 0.1j, 0.02 + 0.3j]})
    assert prepare_pvalue_data(frame, "p", family).empty
    frame["p"] = pd.Series([0.01 + 0.1j, "0.001"], dtype=object)
    result = prepare_pvalue_data(frame, "p", family)
    assert result["neglog10p"].tolist() == [3.0]


def _bad_pvalue_frame(p_col: str = "p_value") -> pd.DataFrame:
    return pd.DataFrame(
        {
            "chr": ["1"] * 6,
            "category": ["a"] * 6,
            "pos": [1, 2, 3, 4, 5, 6],
            p_col: BAD_PVALUES,
        }
    )


def test_eqtl_preparation_uses_the_shared_policy():
    raw = pd.DataFrame(
        {
            "pos": [1, 2, 3],
            "p_value": [1e-6, None, 2.0],
        }
    )
    result = prepare_eqtl_for_plotting(raw)
    expected = prepare_pvalue_data(raw, "p_value", "eqtl")
    pd.testing.assert_frame_equal(result, expected)


@pytest.mark.parametrize(
    "prepare", [prepare_eqtl_for_plotting, prepare_finemapping_for_plotting]
)
class TestPreparedRegion:
    """A region is chrom, start and end together, or not given at all."""

    FRAME = pd.DataFrame(
        {"chr": [1, 1, 2], "pos": [10, 90, 10], "p_value": 0.01, "pip": 0.5}
    )

    @pytest.mark.parametrize(
        "region",
        [
            {"chrom": 1},
            {"start": 1},
            {"end": 50},
            {"chrom": 1, "start": 1},
            {"chrom": 1, "end": 50},
            {"start": 1, "end": 50},
        ],
        ids="+".join,
    )
    def test_part_of_a_region_is_rejected(self, prepare, region):
        with pytest.raises(ValidationError):
            prepare(self.FRAME, **region)

    @pytest.mark.parametrize(
        ("region", "rows"), [({}, 3), ({"chrom": 1, "start": 0, "end": 50}, 1)]
    )
    def test_whole_or_absent_region_is_accepted(self, prepare, region, rows):
        assert len(prepare(self.FRAME, **region)) == rows


@pytest.mark.parametrize(
    ("entry_point", "family"),
    [
        (
            lambda df: (
                prepare_genomewide_frames([df], GenomeWideConfig(), species="human")[
                    0
                ].frame
            ),
            "genome-wide",
        ),
        (lambda df: prepare_categorical_data(df, "category").frame, "genome-wide"),
    ],
    ids=["manhattan", "categorical"],
)
def test_entry_points_keep_the_same_survivors(entry_point, family):
    """Every DataFrame-returning entry point drops the same bad rows."""
    raw = _bad_pvalue_frame()
    expected = prepare_pvalue_data(raw, "p_value", family)

    result = entry_point(raw)

    # Both projections retain source indices. Only genomic plots use positions.
    assert result.index.tolist() == expected.index.tolist()
    assert result["p_value"].tolist() == expected["p_value"].tolist()


def test_qq_excludes_exact_zero_pvalues():
    """QQ is the one entry point on the strict ``(0, 1]`` domain."""
    raw = _bad_pvalue_frame()
    expected = prepare_pvalue_data(raw, "p_value", "qq")

    result = prepare_qq_data(raw)

    assert result.n_variants == len(expected)


@pytest.mark.parametrize(
    ("entry_point", "message"),
    [
        (
            lambda df: prepare_genomewide_frames(
                [df], GenomeWideConfig(), species="human"
            ),
            "All rows have invalid p-values",
        ),
        (
            lambda df: prepare_categorical_data(df, "category"),
            "All rows have invalid p-values",
        ),
        (lambda df: prepare_qq_data(df), "No valid p-values"),
    ],
    ids=["manhattan", "categorical", "qq"],
)
def test_entry_points_raise_when_nothing_survives(entry_point, message):
    """Manhattan-family and QQ raise rather than returning an empty frame."""
    raw = pd.DataFrame(
        {
            "chr": ["1", "1"],
            "category": ["a", "a"],
            "pos": [1, 2],
            "p_value": [2.0, -1.0],
        }
    )

    with pytest.raises(ValueError, match=message):
        entry_point(raw)


class TestPValueValidation:
    """Tests for p-value validation and NaN handling."""

    @pytest.fixture
    def speciesless_plotter(self):
        """Create plotter instance."""
        return LocusZoomPlotter(species=None)

    def test_plot_handles_nan_pvalues_with_warning(
        self, speciesless_plotter, warning_records
    ):
        """A NaN p-value is dropped from the plot with a warning."""
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2", "rs3"],
                "chr": [1, 1, 1],
                "pos": [1100000, 1500000, 1900000],
                "p_value": [1e-8, np.nan, 0.01],  # One NaN p-value
            }
        )

        fig = speciesless_plotter.plot(
            gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )
        assert set(PROBES["matplotlib"].marker_x(fig)) == {1100000.0, 1900000.0}
        assert any("1 NaN p-values" in line for line in warning_records)

    def test_plot_stacked_handles_all_nan_pvalues(self, speciesless_plotter):
        """plot_stacked should handle region with all NaN p-values.

        Regression test: idxmin() on all-NaN series returns NaN,
        causing subsequent loc to fail.
        """
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2", "rs3"],
                "chr": [1, 1, 1],
                "pos": [1100000, 1500000, 1900000],
                "p_value": [np.nan, np.nan, np.nan],  # All NaN
            }
        )

        fig = speciesless_plotter.plot_stacked(
            [gwas_df],
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )
        assert PROBES["matplotlib"].marker_x(fig) == []

    def test_plot_handles_out_of_range_pvalues(
        self, speciesless_plotter, warning_records
    ):
        """A p-value outside [0, 1] is dropped from the plot with a warning."""
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2", "rs3"],
                "chr": [1, 1, 1],
                "pos": [1100000, 1500000, 1900000],
                "p_value": [-0.1, 1.5, 0.05],  # Out of range values
            }
        )

        fig = speciesless_plotter.plot(
            gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )
        assert set(PROBES["matplotlib"].marker_x(fig)) == {1900000.0}
        assert any("2 p-values outside [0, 1]" in line for line in warning_records)

    def test_prepare_pvalue_data_filters_invalid_range(self, warning_records):
        """prepare_pvalue_data filters out-of-range p-values (< 0 or > 1)."""
        df = pd.DataFrame(
            {
                "pos": [1100000, 1500000, 1700000, 1900000],
                "p_value": [0.001, 0.5, -0.1, 1.5],
            }
        )

        result = prepare_pvalue_data(df.copy(), "p_value", "regional")

        # Only valid rows (0.001, 0.5) should remain
        assert len(result) == 2
        assert "neglog10p" in result.columns
        assert np.isfinite(result["neglog10p"]).all()
        assert (result["neglog10p"] > 0).all()

        assert any("2 p-values outside [0, 1]" in line for line in warning_records)

    def test_prepare_pvalue_data_filters_nan(self, warning_records):
        """prepare_pvalue_data filters NaN p-values."""
        df = pd.DataFrame(
            {
                "pos": [1100000, 1500000, 1900000],
                "p_value": [0.001, np.nan, 0.5],
            }
        )

        result = prepare_pvalue_data(df.copy(), "p_value", "regional")

        # NaN row filtered out
        assert len(result) == 2
        assert not result["p_value"].isna().any()

        assert any("1 NaN p-values" in line for line in warning_records)

    def test_prepare_pvalue_data_clips_very_small(self):
        """prepare_pvalue_data clips very small p-values to 1e-300."""
        df = pd.DataFrame(
            {
                "pos": [1100000],
                "p_value": [1e-310],  # Smaller than 1e-300
            }
        )

        result = prepare_pvalue_data(df.copy(), "p_value", "regional")

        # Clipped to 1e-300, so -log10 is 300 rather than inf
        assert len(result) == 1
        assert result["neglog10p"].iloc[0] == pytest.approx(300.0)
        assert not np.isinf(result["neglog10p"]).any()

    def test_prepare_pvalue_data_preserves_valid_data(self):
        """prepare_pvalue_data passes through all-valid data unchanged."""
        df = pd.DataFrame(
            {
                "pos": [1100000, 1500000, 1900000],
                "p_value": [0.001, 0.5, 1e-8],
            }
        )

        result = prepare_pvalue_data(df.copy(), "p_value", "regional")

        assert len(result) == 3
        assert result["neglog10p"].iloc[0] == pytest.approx(3.0)
        assert result["neglog10p"].iloc[1] == pytest.approx(-np.log10(0.5))
        assert result["neglog10p"].iloc[2] == pytest.approx(8.0)

    def test_plot_stacked_lead_detection_excludes_out_of_range(
        self, speciesless_plotter
    ):
        """Lead SNP auto-detection should exclude out-of-range p-values.

        Regression test: lead detection only filtered NaN but not out-of-range
        p-values, so a lead SNP with p=-0.1 could be selected and then removed
        by prepare_pvalue_data, causing missing lead highlighting.
        """
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2", "rs3"],
                "chr": [1, 1, 1],
                "pos": [1100000, 1500000, 1900000],
                # rs1 has smallest absolute value but is invalid (negative)
                # rs3 should be selected as lead (smallest valid p-value)
                "p_value": [-0.1, 0.5, 0.001],
            }
        )

        fig = speciesless_plotter.plot_stacked(
            [gwas_df],
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )
        lead_x = PROBES["matplotlib"].marker_x(fig, color=LEAD_SNP_COLOR)
        assert lead_x == [1900000.0]

    def test_plot_stacked_all_invalid_pvalues(self, speciesless_plotter):
        """plot_stacked should handle region with all out-of-range p-values."""
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2"],
                "chr": [1, 1],
                "pos": [1100000, 1500000],
                "p_value": [-0.1, 1.5],  # All invalid
            }
        )

        fig = speciesless_plotter.plot_stacked(
            [gwas_df],
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )
        assert PROBES["matplotlib"].marker_x(fig) == []


class TestPvalueTransformation:
    """Tests for p-value transformation helper."""

    def test_prepare_pvalue_data_adds_neglog10p_column(self):
        """Helper creates neglog10p column from p-values."""
        df = pd.DataFrame({"pval": [0.01, 0.001, 1e-8]})

        result = prepare_pvalue_data(df.copy(), "pval", "regional")

        assert "neglog10p" in result.columns
        assert result["neglog10p"].iloc[0] == pytest.approx(2.0)  # -log10(0.01)
        assert result["neglog10p"].iloc[1] == pytest.approx(3.0)  # -log10(0.001)
        assert result["neglog10p"].iloc[2] == pytest.approx(8.0)  # -log10(1e-8)

    def test_prepare_pvalue_data_clips_extreme_values(self):
        """Extremely small p-values are clipped to avoid -inf."""
        df = pd.DataFrame({"pval": [1e-350, 0.0]})  # Would be -inf without clipping

        result = prepare_pvalue_data(df.copy(), "pval", "regional")

        # Should be clipped to 1e-300, giving ~300
        assert result["neglog10p"].iloc[0] == pytest.approx(300.0)
        assert result["neglog10p"].iloc[1] == pytest.approx(300.0)
        assert not np.isinf(result["neglog10p"]).any()


class TestPlotStackedProperties:
    """Property-based tests for stacked plots."""

    @hyp_settings(max_examples=10, deadline=None)
    @given(gwas_dataframes(min_snps=5, max_snps=30))
    def test_plot_stacked_with_duplicated_data(self, df):
        """Draw one panel per frame, each carrying the same points."""
        plotter = LocusZoomPlotter(species="canine")
        chrom = df["chr"].iloc[0]
        start = int(df["pos"].min())
        end = int(df["pos"].max())

        fig = plotter.plot_stacked(
            [df, df.copy()],
            chrom=chrom,
            start=start,
            end=end,
            display=DisplayConfig(show_recombination=False),
        )

        top, bottom = fig.get_axes()
        drawn = [
            sorted(
                (float(x), float(y))
                for collection in ax.collections
                for x, y in collection.get_offsets()
            )
            for ax in (top, bottom)
        ]
        assert drawn[0] == drawn[1]
        assert drawn[0]


class TestNaNPvalues:
    """Test handling of NaN p-values in plots."""

    def test_plot_with_all_nan_pvalues_draws_no_points(self, regional_plotter):
        """Render an empty association panel rather than raising."""
        gwas_df = pd.DataFrame(
            {
                "chr": 1,
                "rs": ["rs1", "rs2", "rs3"],
                "pos": [1100000, 1500000, 1900000],
                "p_value": [np.nan, np.nan, np.nan],
            }
        )

        fig = regional_plotter.plot(
            gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )

        assert set(PROBES["matplotlib"].marker_x(fig)) == set()


class TestRegionalPlotColumnValidation:
    """Test column validation in regional plots."""

    def test_plot_missing_pos_col_raises(self, regional_plotter):
        """Plot with missing position column should raise ValidationError."""
        from pylocuszoom.exceptions import ValidationError

        df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2"],
                "p_value": [1e-8, 0.01],
                # missing 'pos' column
            }
        )

        with pytest.raises(ValidationError, match="pos"):
            regional_plotter.plot(
                df,
                chrom=1,
                start=1000000,
                end=2000000,
            )

    def test_plot_missing_p_col_raises(self, regional_plotter):
        """Plot with missing p-value column should raise ValidationError."""
        from pylocuszoom.exceptions import ValidationError

        df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2"],
                "pos": [1100000, 1900000],
                # missing 'p_value' column
            }
        )

        with pytest.raises(ValidationError, match="p_value"):
            regional_plotter.plot(
                df,
                chrom=1,
                start=1000000,
                end=2000000,
            )


def _policy_frame(value):
    """Two chromosome-1 rows: a good p-value and the one under test."""
    return pd.DataFrame(
        {
            "chr": [1, 1],
            "pos": [100, 200],
            "p_value": [1e-6, value],
            "phenotype": ["a", "b"],
            "rs": ["rs1", "rs2"],
        }
    )


def _regional_points(df):
    fig = LocusZoomPlotter(species=None).plot(
        df,
        chrom=1,
        start=1,
        end=1000,
        display=DisplayConfig(show_recombination=False, snp_labels=False),
    )
    return len(set(PROBES["matplotlib"].marker_x(fig)))


def _genome_wide_points(df):
    """Count the policy rows drawn beside a chromosome-2 row that spans the axis."""
    from pylocuszoom import ManhattanPlotter

    spanned = pd.concat([df, _policy_frame(1e-6).iloc[:1].assign(chr=2)])
    fig = ManhattanPlotter(species="human").plot_manhattan(spanned)
    return len(PROBES["matplotlib"].marker_x(fig)) - 1


def _qq_points(df):
    from pylocuszoom import ManhattanPlotter

    return len(
        PROBES["matplotlib"].marker_x(ManhattanPlotter(species="human").plot_qq(df))
    )


def _eqtl_points(df):
    from pylocuszoom import PanelInputs

    fig = LocusZoomPlotter(species=None).plot(
        _policy_frame(1e-3),
        chrom=1,
        start=1,
        end=1000,
        display=DisplayConfig(show_recombination=False, snp_labels=False),
        panels=PanelInputs(eqtl=EqtlInput(data=df)),
    )
    return len(PROBES["matplotlib"].marker_x(fig, panel=1))


def _phewas_points(df):
    from pylocuszoom import StatsPlotter

    fig = StatsPlotter().plot_phewas(df, variant_id="rs1")
    return sum(len(c.get_offsets()) for c in fig.axes[0].collections)


def _coloc_points(df):
    from pylocuszoom import ColocPlotter

    frame = df.rename(columns={"p_value": "p_gwas"}).assign(p_eqtl=1e-3)
    fig = ColocPlotter().plot_coloc(frame, frame)
    return sum(len(c.get_offsets()) for c in fig.axes[0].collections)


def _loaded_rows(df, tmp_path):
    from pylocuszoom import load_gwas_catalog

    path = tmp_path / "sumstats.tsv"
    df.rename(
        columns={"chr": "chromosome", "pos": "base_pair_location", "rs": "variant_id"}
    ).to_csv(path, sep="\t", index=False)
    return len(load_gwas_catalog(path))


POLICY_ENTRY_POINTS = {
    "regional": _regional_points,
    "genome-wide": _genome_wide_points,
    "qq": _qq_points,
    "eqtl": _eqtl_points,
    "phewas": _phewas_points,
    "coloc": _coloc_points,
    "loader": _loaded_rows,
}


class TestPValuePolicyTable:
    """Each family drops or rejects a bad p-value exactly as its row says."""

    def test_every_family_has_an_entry_point(self):
        from pylocuszoom._data import P_VALUE_POLICY

        assert set(P_VALUE_POLICY) == set(POLICY_ENTRY_POINTS)

    @pytest.mark.parametrize("family", sorted(POLICY_ENTRY_POINTS))
    @pytest.mark.parametrize(
        "value",
        [np.nan, 0.0, 1.5, "NS", 0.1 + 0.03j],
        ids=["nan", "zero", "above-one", "text", "complex"],
    )
    @pytest.mark.filterwarnings("error:.*complex.*")
    def test_family_follows_its_policy_row(self, family, value, tmp_path):
        from pylocuszoom import ValidationError
        from pylocuszoom._data import P_VALUE_POLICY

        policy = P_VALUE_POLICY[family]
        valid = value == 0.0 and policy.allow_zero
        entry_point = POLICY_ENTRY_POINTS[family]
        call = (
            (lambda: entry_point(_policy_frame(value), tmp_path))
            if family == "loader"
            else (lambda: entry_point(_policy_frame(value)))
        )

        if policy.reject_invalid and not valid:
            with pytest.raises(ValidationError, match="p_(value|gwas)"):
                call()
        else:
            assert call() == (2 if valid else 1)


@pytest.mark.parametrize("dtype", ["float32", "Float32", "Int64"])
def test_zero_p_values_clip_in_narrow_dtypes(dtype):
    frame = pd.DataFrame({"p": pd.Series([0, 1], dtype=dtype)})
    prepared = prepare_pvalue_data(frame, "p", "genome-wide")
    np.testing.assert_allclose(prepared["neglog10p"], [300, 0])
