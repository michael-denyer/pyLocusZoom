"""Tests for the GWAS summary-statistic file loaders."""

import gzip
import io
import os
from pathlib import Path

import pytest

from pylocuszoom.exceptions import LoaderValidationError
from pylocuszoom.loaders import (
    load_bolt_lmm,
    load_gemma,
    load_gwas,
    load_gwas_catalog,
    load_plink_assoc,
    load_regenie,
    load_saige,
)


@pytest.mark.parametrize("value", ["wrong", "inf", "-1", "NA", "True"])
def test_regenie_bad_log_score_names_source(value):
    with pytest.raises(LoaderValidationError, match="LOG10P"):
        load_regenie(io.StringIO(f"CHROM GENPOS ID LOG10P\n1 100 a {value}\n"))


@pytest.mark.parametrize("column", ["BP", "SNP"])
def test_plink_rejects_repeated_raw_header(column):
    text = f"CHR BP P SNP {column}\n1 100 .002 a 137\n"
    with pytest.raises(LoaderValidationError, match=f"duplicate.*{column}"):
        load_plink_assoc(io.StringIO(text))


def test_plink_keeps_real_numbered_metadata(tmp_path):
    path = tmp_path / "data.assoc.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("CHR BP P SNP BP.1\n1 100 .002 a 137\n")
    assert load_plink_assoc(path)["BP.1"].tolist() == [137]


@pytest.mark.parametrize("duplicate", [True, False])
def test_plink_reads_nonseekable_streams(duplicate):
    class Pipe(io.StringIO):
        def seekable(self):
            return False

        def tell(self):
            raise io.UnsupportedOperation("not seekable")

        def seek(self, *args):
            raise io.UnsupportedOperation("not seekable")

    if duplicate:
        with pytest.raises(LoaderValidationError, match="duplicate.*BP"):
            load_plink_assoc(Pipe("CHR BP P SNP BP\n1 100 .1 001 137\n"))
    else:
        assert load_plink_assoc(Pipe("CHR BP P SNP\n1 100 .1 001\n"))[
            "rs"
        ].tolist() == ["001"]


@pytest.mark.skipif(not Path("/dev/fd").is_dir(), reason="requires pipe paths")
def test_plink_header_inspection_reads_a_pipe_path_once():
    read_fd, write_fd = os.pipe()
    with os.fdopen(read_fd, "rb") as source:
        with os.fdopen(write_fd, "wb") as sink:
            sink.write(b"CHR BP P SNP\n1 100 .1 001\n")
        frame = load_plink_assoc(f"/dev/fd/{source.fileno()}")
    assert frame["rs"].tolist() == ["001"]


@pytest.mark.parametrize(
    "left,right,target",
    [
        ("BP", "POS", "pos"),
        ("SNP", "ID", "rs"),
        ("CHR", "CHROM", "chr"),
    ],
)
def test_plink_requires_one_source_for_each_variant_role(left, right, target):
    text = f"CHR BP P SNP {right}\n1 100 .1 rsA 137\n"
    with pytest.raises(LoaderValidationError, match=f"{left}.*{right}.*{target}"):
        load_plink_assoc(io.StringIO(text))


class TestPLINKLoader:
    """Tests for PLINK association file loader."""

    @pytest.fixture
    def plink_glm_hash_file(self, tmp_path):
        """Create a PLINK2 --glm file with its native '#CHROM' header line."""
        content = """#CHROM\tPOS\tID\tREF\tALT\tA1\tTEST\tOBS_CT\tBETA\tSE\tT_STAT\tP
1\t1000000\trs123\tA\tG\tG\tADD\t1000\t0.5\t0.2\t2.5\t0.01
1\t1001000\trs456\tC\tT\tT\tADD\t1000\t0.3\t0.15\t1.5\t0.1
1\t1002000\trs789\tG\tA\tA\tADD\t1000\t-0.2\t0.1\t-1.0\t1e-8
"""
        filepath = tmp_path / "glm_hash.assoc.linear"
        filepath.write_text(content)
        return filepath

    @pytest.fixture
    def plink_glm_file(self, tmp_path):
        """Create a PLINK2 --glm file with the leading '#' stripped."""
        content = """CHROM\tPOS\tID\tREF\tALT\tA1\tTEST\tOBS_CT\tBETA\tSE\tT_STAT\tP
1\t1000000\trs123\tA\tG\tG\tADD\t1000\t0.5\t0.2\t2.5\t0.01
1\t1001000\trs456\tC\tT\tT\tADD\t1000\t0.3\t0.15\t1.5\t0.1
1\t1002000\trs789\tG\tA\tA\tADD\t1000\t-0.2\t0.1\t-1.0\t1e-8
"""
        filepath = tmp_path / "glm.assoc.linear"
        filepath.write_text(content)
        return filepath

    def test_load_plink_glm_native_hash_header(self, plink_glm_hash_file):
        """Load a PLINK2 --glm file with its native '#CHROM' header line.

        pandas treats '#' as a comment prefix, so a spec-level comment="#"
        swallowed the header and promoted the first variant to column labels.
        The chr candidate '#CHROM' exists precisely for this header.
        """
        df = load_plink_assoc(plink_glm_hash_file)

        assert len(df) == 3, "the header line must not be counted as a variant"
        assert df["chr"].iloc[0] == 1
        assert df["pos"].iloc[0] == 1000000
        assert df["rs"].iloc[0] == "rs123"
        assert df["p_value"].iloc[0] == 0.01

    def test_load_gwas_detects_plink2_glm(self, plink_glm_hash_file):
        """A .glm.linear name routes to the PLINK loader, not the warn-default."""
        renamed = plink_glm_hash_file.parent / "plink2.PHENO1.glm.linear"
        plink_glm_hash_file.rename(renamed)

        df = load_gwas(renamed)

        assert len(df) == 3
        assert df["rs"].iloc[0] == "rs123"

    def test_load_plink_glm_style_aliases_without_hash(self, plink_glm_file):
        """Map PLINK2 --glm aliases when no '#' hides the header row."""
        df = load_plink_assoc(plink_glm_file)

        assert len(df) == 3  # Not 2; no '#' line for comment="#" to swallow
        assert df["pos"].iloc[0] == 1000000  # POS, the second pos_col candidate
        assert df["rs"].iloc[0] == "rs123"  # ID, the second rs_col candidate
        assert df["chr"].iloc[0] == 1  # CHROM, the third chr candidate
        assert df["p_value"].iloc[0] == 0.01

    def test_load_plink_assoc_basic(self, plink_assoc_file):
        """Test basic PLINK file loading."""
        df = load_plink_assoc(plink_assoc_file)

        assert "pos" in df.columns
        assert "p_value" in df.columns
        assert "rs" in df.columns
        assert len(df) == 3

    def test_load_plink_assoc_values_correct(self, plink_assoc_file):
        """Test that loaded values are correct."""
        df = load_plink_assoc(plink_assoc_file)

        assert df["pos"].iloc[0] == 1000000
        assert df["p_value"].iloc[0] == 0.01
        assert df["rs"].iloc[0] == "rs123"

    @pytest.mark.parametrize("source_column", ["SNP", "ID", "variant_id"])
    def test_preserves_literal_ids_and_numeric_missing_values(
        self, tmp_path, source_column
    ):
        path = tmp_path / "result.assoc"
        path.write_text(
            f"CHR BP {source_column} P BETA\n1 100 0001 0.01 NA\n1 200 NA 0.02 0.2\n"
        )

        df = load_plink_assoc(path)

        assert df["rs"].tolist() == ["0001", "NA"]
        assert df["BETA"].isna().tolist() == [True, False]
        assert df["BETA"].iloc[1] == 0.2


class TestREGENIELoader:
    """Tests for REGENIE file loader."""

    @pytest.fixture
    def regenie_p_only_file(self, tmp_path):
        """Create a REGENIE file carrying a raw P column and no LOG10P."""
        content = """CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ P
1 1000000 rs123 A G 0.3 1000 ADD 0.5 0.2 6.25 0.004
1 1001000 rs456 C T 0.2 1000 ADD 0.3 0.15 4.0 0.05
1 1002000 rs789 G A 0.4 1000 ADD -0.2 0.1 4.0 2e-9
"""
        filepath = tmp_path / "test_p_only.regenie"
        filepath.write_text(content)
        return filepath

    def test_load_regenie_renames_raw_p_column(self, regenie_p_only_file):
        """Test that REGENIE renames P when LOG10P is absent."""
        df = load_regenie(regenie_p_only_file)

        assert df["p_value"].iloc[0] == 0.004  # Taken as-is, not 10**(-0.004)
        assert df["p_value"].iloc[2] == pytest.approx(2e-9, rel=0.01)

    def test_load_regenie_basic(self, regenie_file):
        """Test basic REGENIE file loading."""
        df = load_regenie(regenie_file)

        assert "pos" in df.columns
        assert "p_value" in df.columns
        assert "rs" in df.columns
        assert len(df) == 3

    def test_load_regenie_log10p_conversion(self, regenie_file):
        """Test that LOG10P is converted to p-value."""
        df = load_regenie(regenie_file)

        # LOG10P=2.0 -> p=0.01, LOG10P=8.0 -> p=1e-8
        assert df["p_value"].iloc[0] == pytest.approx(0.01, rel=0.01)
        assert df["p_value"].iloc[2] == pytest.approx(1e-8, rel=0.01)

    @staticmethod
    def _log10p_file(tmp_path, values):
        header = "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P"
        rows = [
            f"1 {1000 + i} rs{i} A G 0.3 1000 ADD 0.5 0.2 6.25 {value}"
            for i, value in enumerate(values)
        ]
        filepath = tmp_path / "log10p.regenie"
        filepath.write_text("\n".join([header, *rows]) + "\n")
        return filepath

    def test_log10p_beyond_float_range_loads_at_the_plot_floor(self, tmp_path):
        """LOG10P exists for p below the float range; 350.5 must not become 0."""
        df = load_regenie(self._log10p_file(tmp_path, ["350.5", "2.0"]))

        assert df["p_value"].tolist() == pytest.approx([1e-300, 0.01])

    def test_integer_log10p_column_loads(self, tmp_path):
        df = load_regenie(self._log10p_file(tmp_path, ["7", "2"]))

        assert df["p_value"].tolist() == pytest.approx([1e-7, 0.01])


class TestSAIGELoader:
    """Tests for SAIGE file loader."""

    @pytest.fixture
    def saige_file(self, tmp_path):
        """Create a temporary SAIGE file with both p.value columns."""
        content = """CHR\tPOS\tMarkerID\tp.value\tp.value.NA
1\t1000000\trs123\t0.01\t0.005
1\t1001000\trs456\t0.05\t0.04
1\t1002000\trs789\t1e-8\t1e-9
"""
        filepath = tmp_path / "test.saige"
        filepath.write_text(content)
        return filepath

    @pytest.fixture
    def saige_file_no_spa(self, tmp_path):
        """Create a SAIGE file with only the unadjusted p.value.NA column."""
        content = """CHR\tPOS\tMarkerID\tp.value.NA
1\t1000000\trs123\t0.01
1\t1001000\trs456\t0.05
"""
        filepath = tmp_path / "test_nospa.saige"
        filepath.write_text(content)
        return filepath

    def test_load_saige_prefers_spa_adjusted(self, saige_file):
        """SAIGE reports the SPA-adjusted result in p.value."""
        df = load_saige(saige_file)

        assert "p_value" in df.columns
        assert df["p_value"].tolist() == [0.01, 0.05, 1e-8]

    def test_load_saige_falls_back_to_unadjusted_pvalue(self, saige_file_no_spa):
        df = load_saige(saige_file_no_spa)

        assert "p_value" in df.columns
        assert df["p_value"].iloc[0] == 0.01

    def test_load_saige_basic(self, saige_file):
        """Test basic SAIGE file loading."""
        df = load_saige(saige_file)

        assert "pos" in df.columns
        assert "p_value" in df.columns
        assert "rs" in df.columns
        assert len(df) == 3


class TestBOLTLMMLoader:
    """Tests for BOLT-LMM file loader."""

    @pytest.fixture
    def bolt_file(self, tmp_path):
        """Create a temporary BOLT-LMM stats file."""
        content = """SNP\tCHR\tBP\tGENPOS\tALLELE1\tALLELE0\tA1FREQ\tF_MISS\tBETA\tSE\tP_BOLT_LMM_INF\tP_BOLT_LMM
rs123\t1\t1000000\t0.01\tA\tG\t0.3\t0.01\t0.5\t0.2\t0.01\t0.005
rs456\t1\t1001000\t0.02\tC\tT\t0.2\t0.02\t0.3\t0.15\t0.05\t0.04
rs789\t1\t1002000\t0.03\tG\tA\t0.4\t0.01\t-0.2\t0.1\t1e-8\t1e-9
"""
        filepath = tmp_path / "test.stats"
        filepath.write_text(content)
        return filepath

    @pytest.fixture
    def bolt_file_inf_only(self, tmp_path):
        """Create BOLT-LMM file with only infinitesimal p-value."""
        content = """SNP\tCHR\tBP\tALLELE1\tALLELE0\tA1FREQ\tBETA\tSE\tP_BOLT_LMM_INF
rs123\t1\t1000000\tA\tG\t0.3\t0.5\t0.2\t0.01
"""
        filepath = tmp_path / "test_inf.stats"
        filepath.write_text(content)
        return filepath

    def test_load_bolt_basic(self, bolt_file):
        """Test basic BOLT-LMM file loading."""
        df = load_bolt_lmm(bolt_file)

        assert "pos" in df.columns
        assert "p_value" in df.columns
        assert "rs" in df.columns
        assert len(df) == 3

    def test_load_bolt_prefers_full_model(self, bolt_file):
        """Test that BOLT-LMM loader prefers P_BOLT_LMM over P_BOLT_LMM_INF."""
        df = load_bolt_lmm(bolt_file)

        # Should use P_BOLT_LMM (full model), not P_BOLT_LMM_INF
        assert df["p_value"].iloc[0] == 0.005  # Not 0.01
        assert df["p_value"].iloc[2] == pytest.approx(1e-9, rel=0.01)

    def test_load_bolt_fallback_to_inf(self, bolt_file_inf_only):
        """Test that BOLT-LMM loader falls back to P_BOLT_LMM_INF."""
        df = load_bolt_lmm(bolt_file_inf_only)

        assert "p_value" in df.columns
        assert df["p_value"].iloc[0] == 0.01


class TestGEMMALoader:
    """Tests for GEMMA file loader."""

    @pytest.fixture
    def gemma_file(self, tmp_path):
        """Create a temporary GEMMA .assoc.txt file."""
        content = """chr\trs\tps\tn_miss\tallele1\tallele0\taf\tbeta\tse\tlogl_H1\tl_remle\tp_wald
1\trs123\t1000000\t0\tA\tG\t0.3\t0.5\t0.2\t100\t0.5\t0.01
1\trs456\t1001000\t0\tC\tT\t0.2\t0.3\t0.15\t95\t0.4\t0.05
1\trs789\t1002000\t0\tG\tA\t0.4\t-0.2\t0.1\t110\t0.6\t1e-8
"""
        filepath = tmp_path / "output.assoc.txt"
        filepath.write_text(content)
        return filepath

    @pytest.fixture
    def gemma_lrt_file(self, tmp_path):
        """Create GEMMA file with p_lrt instead of p_wald."""
        content = """chr\trs\tps\tallele1\tallele0\taf\tbeta\tse\tp_lrt
1\trs123\t1000000\tA\tG\t0.3\t0.5\t0.2\t0.02
"""
        filepath = tmp_path / "output_lrt.assoc.txt"
        filepath.write_text(content)
        return filepath

    @pytest.fixture
    def gemma_all_p_file(self, tmp_path):
        """Create a GEMMA file carrying p_wald, p_lrt and p_score together."""
        content = """chr\trs\tps\tallele1\tallele0\taf\tbeta\tse\tp_wald\tp_lrt\tp_score
1\trs123\t1000000\tA\tG\t0.3\t0.5\t0.2\t0.001\t0.02\t0.3
1\trs456\t1001000\tC\tT\t0.2\t0.3\t0.15\t0.004\t0.06\t0.4
"""
        filepath = tmp_path / "output_all_p.assoc.txt"
        filepath.write_text(content)
        return filepath

    def test_load_gemma_prefers_wald_over_lrt_and_score(self, gemma_all_p_file):
        """Test that GEMMA prefers p_wald over p_lrt and p_score."""
        df = load_gemma(gemma_all_p_file)

        assert df["p_value"].iloc[0] == 0.001  # Not 0.02 (p_lrt), not 0.3 (p_score)

    def test_load_gemma_basic(self, gemma_file):
        """Test basic GEMMA file loading."""
        df = load_gemma(gemma_file)

        assert "pos" in df.columns
        assert "p_value" in df.columns
        assert "rs" in df.columns
        assert len(df) == 3

    def test_load_gemma_values(self, gemma_file):
        """Test that values are loaded correctly."""
        df = load_gemma(gemma_file)

        assert df["pos"].iloc[0] == 1000000
        assert df["p_value"].iloc[0] == 0.01

    def test_load_gemma_fallback_to_lrt(self, gemma_lrt_file):
        """Test GEMMA loader falls back to p_lrt when p_wald missing."""
        df = load_gemma(gemma_lrt_file)

        assert "p_value" in df.columns
        assert df["p_value"].iloc[0] == 0.02


class TestGWASCatalogLoader:
    """Tests for GWAS Catalog file loader."""

    @pytest.fixture
    def catalog_file(self, tmp_path):
        """Create a temporary GWAS Catalog file."""
        content = """chromosome\tbase_pair_location\tvariant_id\tp_value\tbeta
1\t1000000\trs123\t0.01\t0.5
1\t1001000\trs456\t0.001\t0.3
1\t1002000\trs789\t1e-8\t-0.2
"""
        filepath = tmp_path / "gwas_catalog.tsv"
        filepath.write_text(content)
        return filepath

    def test_load_gwas_catalog_basic(self, catalog_file):
        """Test basic GWAS Catalog file loading."""
        df = load_gwas_catalog(catalog_file)

        assert "pos" in df.columns
        assert "p_value" in df.columns
        assert "rs" in df.columns
        assert len(df) == 3

    def test_load_gwas_catalog_values(self, catalog_file):
        """Test that values are mapped correctly."""
        df = load_gwas_catalog(catalog_file)

        assert df["pos"].iloc[0] == 1000000
        assert df["p_value"].iloc[0] == 0.01
        assert df["rs"].iloc[0] == "rs123"
