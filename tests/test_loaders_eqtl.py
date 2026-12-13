"""Tests for the eQTL file loaders."""

import pytest

from pylocuszoom.exceptions import LoaderValidationError
from pylocuszoom.loaders import (
    load_eqtl_catalogue,
    load_gtex_eqtl,
    load_matrixeqtl,
)


class TestGTExEQTLLoader:
    """Tests for GTEx eQTL file loader."""

    @pytest.mark.parametrize("chrom", ["chr", "CHR", "Chr", "chr ", " "])
    def test_gtex_needs_chromosome_after_prefix(self, tmp_path, chrom):
        path = tmp_path / "gtex.txt"
        path.write_text(
            f"variant_id\tgene_id\tpval_nominal\n{chrom}_101_A_G_b38\tGENE\t.1\n"
        )
        with pytest.raises(LoaderValidationError, match="variant_id.*chromosome"):
            load_gtex_eqtl(path, gene="other")

    @pytest.mark.parametrize(
        "column,value", [("pos", 900), ("chr", "CHR2"), ("POS", 901)]
    )
    def test_gtex_rejects_conflicting_coordinates_before_gene_filter(
        self, tmp_path, column, value
    ):
        path = tmp_path / "gtex.txt"
        path.write_text(
            f"variant_id\tgene_id\tpval_nominal\t{column}\n"
            f"chr1_100_A_G_b38\tGENE\t0.01\t{value}\n"
        )
        with pytest.raises(LoaderValidationError, match=f"variant_id.*{column}"):
            load_gtex_eqtl(path, gene="absent")

    def test_gtex_accepts_matching_normalized_coordinates(self, tmp_path):
        path = tmp_path / "gtex.txt"
        path.write_text(
            "variant_id\tgene_id\tpval_nominal\tchr\tpos\nchr1_100_A_G_b38\tGENE\t0.01\tCHR1\t100\n"
        )
        assert load_gtex_eqtl(path)[["chr", "pos"]].values.tolist() == [["1", 100]]

    @pytest.fixture
    def gtex_file(self, tmp_path):
        """Create a temporary GTEx eQTL file."""
        content = """variant_id\tgene_id\tpval_nominal\tslope
chr1_1000000_A_G_b38\tENSG00001\t1e-6\t0.5
chr1_1001000_C_T_b38\tENSG00001\t0.01\t-0.3
"""
        filepath = tmp_path / "gtex.txt"
        filepath.write_text(content)
        return filepath

    def test_load_gtex_effect_size_column(self, gtex_file):
        """Test that GTEx loader outputs effect_size column (not effect)."""
        df = load_gtex_eqtl(gtex_file)

        # Should standardize to effect_size for compatibility with plotter
        assert "effect_size" in df.columns
        assert df["effect_size"].iloc[0] == 0.5

    @pytest.mark.parametrize("query", ["ensg001", "BRCA1", "phenotype.1"])
    def test_gene_filter_matches_all_present_identifier_fields(self, tmp_path, query):
        path = tmp_path / "gtex.txt"
        path.write_text(
            "gene_id\tgene_name\tphenotype_id\tvariant_id\tpval_nominal\n"
            "ENSG001.2\tBRCA1\tphenotype.1\tchr1_100_A_G_b38\t0.01\n"
            "ENSG002.1\t\tphenotype.2\tchr1_200_A_G_b38\t0.02\n"
        )

        df = load_gtex_eqtl(path, gene=query)

        assert df["pos"].tolist() == [100]
        assert df["gene"].tolist() == ["ENSG001.2"]
        assert df["gene_name"].tolist() == ["BRCA1"]

    def test_gene_filter_keeps_canonical_gene_alongside_aliases(self, tmp_path):
        path = tmp_path / "gtex.txt"
        path.write_text(
            "gene\tgene_id\tgene_name\tvariant_id\tpval_nominal\n"
            "primary\tENSG001.2\tBRCA1\tchr1_100_A_G_b38\t0.01\n"
        )

        df = load_gtex_eqtl(path, gene="BRCA1")

        assert df["gene"].tolist() == ["primary"]
        assert df["gene_id"].tolist() == ["ENSG001.2"]


class TestEQTLCatalogueLoader:
    """Tests for eQTL Catalogue file loader."""

    @pytest.fixture
    def eqtl_catalogue_file(self, tmp_path):
        """Create a temporary eQTL Catalogue file."""
        content = """molecular_trait_id\tgene_id\tvariant\tchromosome\tposition\tref\talt\tac\tan\tmaf\tbeta\tse\tpvalue
ENSG00001_ENST00001\tENSG00001\t1_1000000_A_G\t1\t1000000\tA\tG\t100\t1000\t0.1\t0.5\t0.1\t1e-6
ENSG00001_ENST00001\tENSG00001\t1_1001000_C_T\t1\t1001000\tC\tT\t200\t1000\t0.2\t-0.3\t0.15\t0.01
"""
        filepath = tmp_path / "eqtl_catalogue.tsv"
        filepath.write_text(content)
        return filepath

    @pytest.fixture
    def eqtl_catalogue_substring_file(self, tmp_path):
        """Create an eQTL Catalogue file whose genes TP5 and TP53 overlap."""
        content = """chromosome\tposition\tgene_id\tbeta\tpvalue
1\t1000000\tTP5\t0.5\t1e-6
1\t1001000\tTP53\t-0.3\t0.01
1\t1002000\tBRCA1\t0.2\t0.02
"""
        filepath = tmp_path / "eqtl_catalogue_substring.tsv"
        filepath.write_text(content)
        return filepath

    def test_load_eqtl_catalogue_basic(self, eqtl_catalogue_file):
        """Test basic eQTL Catalogue file loading."""
        df = load_eqtl_catalogue(eqtl_catalogue_file)

        assert "pos" in df.columns
        assert "p_value" in df.columns
        assert "gene" in df.columns
        assert len(df) == 2

    def test_load_eqtl_catalogue_effect_size_column(self, eqtl_catalogue_file):
        """Test that eQTL Catalogue loader outputs effect_size column."""
        df = load_eqtl_catalogue(eqtl_catalogue_file)

        assert "effect_size" in df.columns
        assert df["effect_size"].iloc[0] == 0.5

    def test_load_eqtl_catalogue_gene_filter(self, eqtl_catalogue_file):
        """Test gene filtering works."""
        df = load_eqtl_catalogue(eqtl_catalogue_file, gene="ENSG00001")

        assert len(df) == 2

    def test_load_eqtl_catalogue_gene_filter_is_substring(
        self, eqtl_catalogue_substring_file
    ):
        """Test that eQTL Catalogue gene filtering matches on substring."""
        df = load_eqtl_catalogue(eqtl_catalogue_substring_file, gene="TP5")

        assert len(df) == 2  # Not 1; "contains" also matches TP53
        assert set(df["gene"]) == {"TP5", "TP53"}

    def test_load_eqtl_catalogue_gene_filter_is_literal_not_regex(
        self, eqtl_catalogue_substring_file
    ):
        """Regex metacharacters in gene filters are matched literally (regex=False)."""
        assert load_eqtl_catalogue(eqtl_catalogue_substring_file, gene="TP.*").empty
        assert load_eqtl_catalogue(
            eqtl_catalogue_substring_file, gene="TP5(unclosed"
        ).empty


class TestMatrixEQTLLoader:
    """Tests for MatrixEQTL file loader."""

    @pytest.fixture
    def matrixeqtl_file(self, tmp_path):
        """Create a temporary MatrixEQTL output file."""
        content = """SNP\tgene\tbeta\tt-stat\tp-value\tFDR
rs123\tBRCA1\t0.5\t3.5\t1e-6\t1e-5
rs456\tBRCA1\t-0.3\t-2.1\t0.03\t0.1
rs789\tTP53\t0.2\t2.0\t0.04\t0.12
"""
        filepath = tmp_path / "matrixeqtl.txt"
        filepath.write_text(content)
        return filepath

    @pytest.fixture
    def matrixeqtl_substring_file(self, tmp_path):
        """Create a MatrixEQTL file whose genes TP5 and TP53 overlap."""
        content = """SNP\tgene\tbeta\tt-stat\tp-value\tFDR
rs123\tTP5\t0.5\t3.5\t1e-6\t1e-5
rs456\tTP53\t-0.3\t-2.1\t0.03\t0.1
rs789\tBRCA1\t0.2\t2.0\t0.04\t0.12
"""
        filepath = tmp_path / "matrixeqtl_substring.txt"
        filepath.write_text(content)
        return filepath

    def test_load_matrixeqtl_basic(self, matrixeqtl_file):
        """Test basic MatrixEQTL file loading."""
        df = load_matrixeqtl(matrixeqtl_file)

        assert "rs" in df.columns
        assert "gene" in df.columns
        assert "p_value" in df.columns
        assert len(df) == 3

    def test_load_matrixeqtl_effect_size_column(self, matrixeqtl_file):
        """Test that MatrixEQTL loader outputs effect_size column."""
        df = load_matrixeqtl(matrixeqtl_file)

        assert "effect_size" in df.columns
        assert df["effect_size"].iloc[0] == 0.5

    def test_load_matrixeqtl_gene_filter(self, matrixeqtl_file):
        """Test gene filtering works."""
        df = load_matrixeqtl(matrixeqtl_file, gene="BRCA1")

        assert len(df) == 2
        assert all(df["gene"] == "BRCA1")

    def test_load_matrixeqtl_gene_filter_is_exact(self, matrixeqtl_substring_file):
        """Test that MatrixEQTL gene filtering matches on equality."""
        df = load_matrixeqtl(matrixeqtl_substring_file, gene="TP5")

        assert len(df) == 1  # Not 2; "exact" excludes TP53
        assert set(df["gene"]) == {"TP5"}


class TestGTExCoordinates:
    def test_loaded_chromosomes_keep_equal_positions_distinct(self, tmp_path):
        import pandas as pd

        from pylocuszoom.eqtl import (
            calculate_colocalization_overlap,
            filter_eqtl_by_region,
        )

        path = tmp_path / "gtex.tsv"
        variants = ["chr1_1000_A_G_b38", "chr2_1000_A_G_b38"]
        pd.DataFrame(
            {
                "variant_id": variants,
                "gene_id": ["GENE1", "GENE1"],
                "pval_nominal": [1e-8, 1e-9],
            }
        ).to_csv(path, sep="\t", index=False)
        loaded = load_gtex_eqtl(path)
        assert loaded["chr"].tolist() == ["1", "2"]
        assert loaded["variant_id"].tolist() == variants
        region = filter_eqtl_by_region(loaded, 1, 900, 1100)
        assert region["variant_id"].tolist() == [variants[0]]
        gwas = pd.DataFrame({"chr": [2], "pos": [1000], "p_value": [1e-8]})
        overlap = calculate_colocalization_overlap(gwas, region)
        assert overlap.empty

    def test_relative_tss_distance_is_not_an_absolute_position(self, tmp_path):
        from pylocuszoom.exceptions import LoaderValidationError

        path = tmp_path / "relative.tsv"
        path.write_text("tss_distance\tpval_nominal\tgene_id\n500\t1e-8\tGENE1\n")
        with pytest.raises(LoaderValidationError, match="pos"):
            load_gtex_eqtl(path)

    @pytest.mark.parametrize("variant", ["bad", "chr1_bad_A_G_b38", None])
    def test_invalid_variant_id_raises_loader_error(self, tmp_path, variant):
        import pandas as pd

        from pylocuszoom.exceptions import LoaderValidationError

        path = tmp_path / "invalid.tsv"
        pd.DataFrame({"variant_id": [variant], "pval_nominal": [1e-8]}).to_csv(
            path, sep="\t", index=False
        )
        with pytest.raises(LoaderValidationError, match="variant_id"):
            load_gtex_eqtl(path)
