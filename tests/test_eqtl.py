"""Tests for eQTL module filtering and colocalization functions."""

import pandas as pd
import pytest

from pylocuszoom.eqtl import (
    EQTLValidationError,
    calculate_colocalization_overlap,
    filter_eqtl_by_gene,
    filter_eqtl_by_region,
    get_eqtl_genes,
    prepare_eqtl_for_plotting,
)
from pylocuszoom.schemas import eqtl_plot_spec
from pylocuszoom.validation import check


class TestValidateEqtlDf:
    """Tests for the plot-time eQTL contract."""

    def test_valid_eqtl_passes(self):
        """Valid eQTL DataFrame passes validation."""
        df = pd.DataFrame(
            {
                "pos": [1000000, 1001000],
                "p_value": [1e-6, 0.01],
            }
        )
        # Should not raise
        check(df, eqtl_plot_spec())

    def test_missing_position_column_fails(self):
        """Missing position column raises EQTLValidationError."""
        df = pd.DataFrame(
            {
                "p_value": [1e-6, 0.01],
            }
        )
        with pytest.raises(EQTLValidationError):
            check(df, eqtl_plot_spec())

    def test_missing_pvalue_column_fails(self):
        """Missing p-value column raises EQTLValidationError."""
        df = pd.DataFrame(
            {
                "pos": [1000000, 1001000],
            }
        )
        with pytest.raises(EQTLValidationError):
            check(df, eqtl_plot_spec())

    def test_custom_column_names(self):
        """Custom column names work correctly."""
        df = pd.DataFrame(
            {
                "position": [1000000, 1001000],
                "pval": [1e-6, 0.01],
            }
        )
        check(df, eqtl_plot_spec(pos_col="position", p_col="pval"))


class TestFilterEqtlByGene:
    """Tests for filter_eqtl_by_gene function."""

    @pytest.fixture
    def multi_gene_eqtl_df(self):
        """Sample eQTL data with multiple genes."""
        return pd.DataFrame(
            {
                "pos": [1000000, 1001000, 1002000, 1003000],
                "p_value": [1e-6, 0.01, 1e-8, 0.05],
                "gene": ["BRCA1", "BRCA1", "TP53", "TP53"],
            }
        )

    def test_filters_to_single_gene(self, multi_gene_eqtl_df):
        """Filters to single gene correctly."""
        result = filter_eqtl_by_gene(multi_gene_eqtl_df, gene="BRCA1")
        assert len(result) == 2
        assert all(result["gene"] == "BRCA1")

    def test_returns_copy(self, multi_gene_eqtl_df):
        """Returns a copy, not a view."""
        result = filter_eqtl_by_gene(multi_gene_eqtl_df, gene="BRCA1")
        result.loc[result.index[0], "p_value"] = 0.99
        assert multi_gene_eqtl_df["p_value"].iloc[0] == 1e-6

    def test_missing_gene_column_raises_error(self):
        """Missing gene column raises EQTLValidationError."""
        df = pd.DataFrame(
            {
                "pos": [1000000],
                "p_value": [1e-6],
            }
        )
        with pytest.raises(EQTLValidationError, match="gene"):
            filter_eqtl_by_gene(df, gene="BRCA1")

    def test_custom_gene_column(self):
        """Custom gene column name works."""
        df = pd.DataFrame(
            {
                "pos": [1000000, 1001000],
                "p_value": [1e-6, 0.01],
                "gene_name": ["BRCA1", "TP53"],
            }
        )
        result = filter_eqtl_by_gene(df, gene="BRCA1", gene_col="gene_name")
        assert len(result) == 1

    def test_no_matching_gene_returns_empty(self, multi_gene_eqtl_df):
        """No matching gene returns empty DataFrame."""
        result = filter_eqtl_by_gene(multi_gene_eqtl_df, gene="NONEXISTENT")
        assert len(result) == 0
        assert isinstance(result, pd.DataFrame)


class TestFilterEqtlByRegion:
    """Tests for filter_eqtl_by_region function."""

    @pytest.fixture
    def multi_chrom_eqtl_df(self):
        """Sample eQTL data spanning a region."""
        return pd.DataFrame(
            {
                "chr": [1, 1, 1, 2],
                "pos": [1000000, 1500000, 2000000, 1500000],
                "p_value": [1e-6, 0.01, 1e-8, 0.05],
            }
        )

    def test_filters_to_region(self, multi_chrom_eqtl_df):
        """Filters to genomic region correctly."""
        result = filter_eqtl_by_region(
            multi_chrom_eqtl_df, chrom=1, start=1200000, end=1800000
        )
        assert len(result) == 1
        assert result["pos"].iloc[0] == 1500000

    def test_filters_by_chromosome(self, multi_chrom_eqtl_df):
        """Filters by chromosome when chr column present."""
        result = filter_eqtl_by_region(
            multi_chrom_eqtl_df, chrom=1, start=0, end=3000000
        )
        assert len(result) == 3
        assert all(result["chr"] == 1)

    def test_no_chr_column_filters_position_only(self):
        """chrom_col=None filters a frame without a chromosome by position."""
        df = pd.DataFrame(
            {
                "pos": [1000000, 1500000, 2000000],
                "p_value": [1e-6, 0.01, 1e-8],
            }
        )
        result = filter_eqtl_by_region(
            df, chrom=1, start=1200000, end=1800000, chrom_col=None
        )
        assert len(result) == 1


class TestGetEqtlGenes:
    """Tests for get_eqtl_genes function."""

    def test_returns_unique_sorted_genes(self):
        """Returns unique genes sorted alphabetically."""
        df = pd.DataFrame(
            {
                "gene": ["TP53", "BRCA1", "TP53", "EGFR"],
            }
        )
        result = get_eqtl_genes(df)
        assert result == ["BRCA1", "EGFR", "TP53"]

    def test_missing_gene_column_returns_empty_list(self):
        """Missing gene column returns empty list."""
        df = pd.DataFrame(
            {
                "pos": [1000000],
            }
        )
        result = get_eqtl_genes(df)
        assert result == []

    def test_handles_nan_values(self):
        """NaN values are excluded."""
        df = pd.DataFrame(
            {
                "gene": ["BRCA1", None, "TP53"],
            }
        )
        result = get_eqtl_genes(df)
        assert result == ["BRCA1", "TP53"]


class TestCalculateColocalizationOverlap:
    """Tests for calculate_colocalization_overlap function."""

    @pytest.fixture
    def coloc_overlap_gwas_df(self):
        """Sample GWAS data."""
        return pd.DataFrame(
            {
                "pos": [1000000, 1001000, 1002000, 1003000],
                "p_value": [1e-6, 0.01, 1e-8, 0.05],
            }
        )

    @pytest.fixture
    def positions_only_eqtl_df(self):
        """Sample eQTL data with some overlap."""
        return pd.DataFrame(
            {
                "pos": [1000000, 1002000, 1004000],  # 1000000 and 1002000 overlap
                "p_value": [1e-7, 1e-6, 1e-8],
            }
        )

    def test_finds_overlapping_significant_snps(
        self, coloc_overlap_gwas_df, positions_only_eqtl_df
    ):
        """Finds SNPs significant in both datasets."""
        result = calculate_colocalization_overlap(
            coloc_overlap_gwas_df,
            positions_only_eqtl_df,
            p_threshold=1e-5,
            common_chrom=1,
        )
        # Only 1000000 and 1002000 are significant in both
        assert len(result) == 2
        assert 1000000 in result["pos"].values
        assert 1002000 in result["pos"].values

    def test_no_overlap_returns_empty(self, coloc_overlap_gwas_df):
        """No overlapping positions returns empty DataFrame."""
        eqtl_no_overlap = pd.DataFrame(
            {
                "pos": [9000000, 9001000],
                "p_value": [1e-10, 1e-10],
            }
        )
        result = calculate_colocalization_overlap(
            coloc_overlap_gwas_df, eqtl_no_overlap, p_threshold=1e-5, common_chrom=1
        )
        assert len(result) == 0

    def test_custom_column_names(self):
        """Custom column names work correctly."""
        gwas = pd.DataFrame(
            {
                "position": [1000000],
                "pvalue": [1e-10],
            }
        )
        eqtl = pd.DataFrame(
            {
                "bp": [1000000],
                "p": [1e-10],
            }
        )
        result = calculate_colocalization_overlap(
            gwas,
            eqtl,
            gwas_pos_col="position",
            eqtl_pos_col="bp",
            gwas_p_col="pvalue",
            eqtl_p_col="p",
            common_chrom=1,
        )
        assert len(result) == 1

    @pytest.mark.parametrize("invalid", [-1.0, 0.0, 1.01, float("nan"), 1e-8 + 1j])
    def test_overlap_rejects_invalid_p_values_in_either_source(self, invalid):
        valid = pd.DataFrame({"chr": [1], "pos": [100], "p_value": [1e-8]})
        bad = valid.assign(p_value=invalid)
        for gwas, eqtl in [(bad, valid), (valid, bad)]:
            with pytest.raises(EQTLValidationError, match="p_value"):
                calculate_colocalization_overlap(gwas, eqtl)

    @pytest.mark.parametrize("threshold", [-1.0, 0.0, 1.01, float("nan")])
    def test_overlap_rejects_invalid_p_value_threshold(self, threshold):
        frame = pd.DataFrame({"chr": [1], "pos": [100], "p_value": [1e-8]})
        with pytest.raises(EQTLValidationError, match="p_threshold"):
            calculate_colocalization_overlap(frame, frame, p_threshold=threshold)

    @pytest.mark.parametrize("faulty", ["GWAS", "eQTL"])
    @pytest.mark.parametrize(
        "fault",
        [
            lambda df: df.drop(columns="pos"),
            lambda df: df.assign(p_value="text"),
            lambda df: df.assign(chr=None),
            lambda df: df.drop(columns="chr"),
            lambda df: df.assign(pos=1.5),
            lambda df: df.assign(p_value=2.0),
        ],
        ids=[
            "no-position",
            "text-p-value",
            "null-chromosome",
            "no-chromosome",
            "fractional-position",
            "p-value-above-one",
        ],
    )
    def test_overlap_error_names_the_faulty_frame(self, faulty, fault):
        frame = pd.DataFrame({"chr": [1], "pos": [100], "p_value": [1e-8]})
        frames = {"GWAS": frame, "eQTL": frame, faulty: fault(frame)}
        with pytest.raises(EQTLValidationError, match=f"^{faulty} DataFrame"):
            calculate_colocalization_overlap(frames["GWAS"], frames["eQTL"])

    @pytest.mark.parametrize("faulty", ["GWAS", "eQTL"])
    def test_overlap_names_the_frame_that_contradicts_common_chrom(self, faulty):
        frame = pd.DataFrame({"chr": [1], "pos": [100], "p_value": [1e-8]})
        frames = {"GWAS": frame, "eQTL": frame, faulty: frame.assign(chr=2)}
        with pytest.raises(EQTLValidationError, match=f"^{faulty} DataFrame"):
            calculate_colocalization_overlap(
                frames["GWAS"], frames["eQTL"], common_chrom=1
            )


class TestPrepareEqtlForPlotting:
    """Tests for prepare_eqtl_for_plotting function."""

    def test_adds_neglog10p_column(self):
        """Adds neglog10p column to DataFrame."""
        df = pd.DataFrame(
            {
                "pos": [1000000],
                "p_value": [1e-6],
            }
        )
        result = prepare_eqtl_for_plotting(df)
        assert "neglog10p" in result.columns
        assert result["neglog10p"].iloc[0] == pytest.approx(6.0)

    def test_filters_by_gene_when_specified(self):
        """Filters by gene when gene parameter provided."""
        df = pd.DataFrame(
            {
                "pos": [1000000, 1001000],
                "p_value": [1e-6, 0.01],
                "gene": ["BRCA1", "TP53"],
            }
        )
        result = prepare_eqtl_for_plotting(df, gene="BRCA1")
        assert len(result) == 1

    def test_filters_by_region_when_specified(self):
        """Filters by region when all region params provided."""
        df = pd.DataFrame(
            {
                "chr": 1,
                "pos": [1000000, 1500000, 2000000],
                "p_value": [1e-6, 0.01, 1e-8],
            }
        )
        result = prepare_eqtl_for_plotting(df, chrom=1, start=1200000, end=1800000)
        assert len(result) == 1

    def test_returns_copy_not_modifying_original(self):
        """Returns a copy without modifying original DataFrame."""
        df = pd.DataFrame(
            {
                "pos": [1000000],
                "p_value": [1e-6],
            }
        )
        result = prepare_eqtl_for_plotting(df)
        assert "neglog10p" not in df.columns
        assert "neglog10p" in result.columns


class TestEqtlPValueValidation:
    """Regression: drop NaN/<=0/>1 p-values before -log10 transform.

    Pre-fix bug: prepare_eqtl_for_plotting() ran -log10(p.clip(1e-300))
    with no NaN/range filtering, so p>1 produced negative neglog10p
    and NaN poisoned downstream axis-limit calculations.
    """

    def test_drops_nan_pvalues(self):
        from pylocuszoom.eqtl import prepare_eqtl_for_plotting

        df = pd.DataFrame(
            {
                "pos": [1, 2, 3],
                "p_value": [1e-6, float("nan"), 1e-3],
            }
        )
        result = prepare_eqtl_for_plotting(df)
        assert len(result) == 2
        assert result["neglog10p"].notna().all()

    def test_drops_pvalues_above_one(self):
        from pylocuszoom.eqtl import prepare_eqtl_for_plotting

        df = pd.DataFrame(
            {
                "pos": [1, 2, 3],
                "p_value": [1e-6, 1.5, 0.5],
            }
        )
        result = prepare_eqtl_for_plotting(df)
        assert len(result) == 2
        # No negative neglog10p (which would happen for p>1)
        assert (result["neglog10p"] >= 0).all()

    def test_drops_pvalues_at_or_below_zero(self):
        from pylocuszoom.eqtl import prepare_eqtl_for_plotting

        df = pd.DataFrame(
            {
                "pos": [1, 2, 3, 4],
                "p_value": [1e-6, 0.0, -0.1, 0.5],
            }
        )
        result = prepare_eqtl_for_plotting(df)
        assert len(result) == 2
        # All finite, all non-negative
        assert result["neglog10p"].notna().all()
        assert (result["neglog10p"] >= 0).all()


class TestOverlapCoordinateContract:
    def test_overlap_retains_all_significant_coordinate_matches(self):
        frame = pd.DataFrame(
            {"chr": [1, 1], "pos": [100, 100], "p_value": [1e-6, 1e-9]}
        )
        result = calculate_colocalization_overlap(frame, frame)
        assert len(result) == 4

    def test_chromosome_spellings_match_on_coordinate(self):
        gwas = pd.DataFrame(
            {"chr": [1, 2], "pos": [1000, 1000], "p_value": [1e-8, 1e-9]}
        )
        eqtl = pd.DataFrame({"chr": ["chr2"], "pos": [1000], "p_value": [1e-8]})
        result = calculate_colocalization_overlap(gwas, eqtl)
        assert len(result) == 1
        assert result["chr"].tolist() == ["2"]
        assert result["p_value_gwas"].tolist() == [1e-9]

    def test_position_only_requires_common_chromosome(self):
        frame = pd.DataFrame({"pos": [1000], "p_value": [1e-8]})
        with pytest.raises(EQTLValidationError, match="common_chrom"):
            calculate_colocalization_overlap(frame, frame)
        result = calculate_colocalization_overlap(frame, frame, common_chrom=1)
        assert result["chr"].tolist() == ["1"]

    def test_common_chromosome_must_agree_with_provided_coordinates(self):
        frame = pd.DataFrame({"chr": [2], "pos": [1000], "p_value": [1e-8]})
        with pytest.raises(EQTLValidationError, match="common_chrom"):
            calculate_colocalization_overlap(frame, frame, common_chrom=1)

    def test_custom_chromosome_columns(self):
        gwas = pd.DataFrame({"chromosome": [1], "pos": [1000], "p_value": [1e-8]})
        eqtl = pd.DataFrame({"CHROM": [2], "pos": [1000], "p_value": [1e-8]})
        assert calculate_colocalization_overlap(
            gwas, eqtl, gwas_chrom_col="chromosome", eqtl_chrom_col="CHROM"
        ).empty

    @pytest.mark.parametrize("duplicated", ["gwas", "eqtl"])
    def test_duplicate_chromosome_columns_are_rejected(self, duplicated):
        frame = pd.DataFrame({"chr": [1], "pos": [1000], "p_value": [1e-8]})
        frames = {"gwas": frame, "eqtl": frame}
        frames[duplicated] = frame[["chr", "chr", "pos", "p_value"]]
        with pytest.raises(EQTLValidationError, match=r"duplicate columns \['chr'\]"):
            calculate_colocalization_overlap(frames["gwas"], frames["eqtl"])


@pytest.mark.parametrize(
    "position",
    [
        None,
        float("nan"),
        "unknown",
        0,
        -1,
        1000.5,
        float("inf"),
        -float("inf"),
        True,
        2**63,
    ],
)
def test_overlap_rejects_invalid_absolute_positions(position):
    frame = pd.DataFrame({"chr": [1], "pos": [position], "p_value": [1e-8]})
    with pytest.raises(EQTLValidationError, match="positive integers"):
        calculate_colocalization_overlap(frame, frame)


@pytest.mark.parametrize("position", [1000, 1000.0, "1000"])
def test_overlap_normalizes_absolute_position_once(position):
    gwas = pd.DataFrame({"chr": [1], "pos": [position], "p_value": [1e-8]})
    eqtl = pd.DataFrame({"chr": ["chr1"], "pos": [1000], "p_value": [1e-9]})
    result = calculate_colocalization_overlap(gwas, eqtl)
    assert result["pos"].tolist() == [1000]
    assert pd.api.types.is_integer_dtype(result["pos"])
    assert result["p_value_gwas"].tolist() == [1e-8]
    assert result["p_value_eqtl"].tolist() == [1e-9]
    assert gwas["pos"].iloc[0] == position
