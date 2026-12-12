"""Column and coordinate pairing contracts for colocalization plots."""

import numpy as np
import pandas as pd
import pytest

from pylocuszoom import ColocConfig, ColocPlotter, ValidationError
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.schemas import coloc_plot_spec
from pylocuszoom.validation import check
from tests.figure_probes import PROBES


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("left,right", [(2, 2), (1, 2), (2, 1)])
def test_coloc_rejects_ambiguous_pairs_after_normalization(backend, left, right):
    frame = pd.DataFrame(
        {"chr": ["1", "chr1"], "pos": [100, 100], "rs": ["a", "b"], "p": [1e-6, 1e-9]}
    )
    gwas = frame.iloc[:left].rename(columns={"p": "p_gwas"})
    eqtl = frame.iloc[:right].rename(columns={"p": "p_eqtl"})
    with pytest.raises(ValidationError, match="one row.*coordinate.*100"):
        ColocPlotter(backend=backend).plot_coloc(gwas, eqtl)


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_coloc_only_requires_unique_pairs_at_shared_coordinates(backend):
    gwas = pd.DataFrame(
        {"chr": [1, 2, 3, 3], "pos": 100, "p_gwas": [1e-6, 1e-9, 1e-7, 1e-8]}
    )
    eqtl = pd.DataFrame({"chr": ["chr2", "chr1"], "pos": 100, "p_eqtl": [1e-4, 1e-3]})
    fig = ColocPlotter(backend=backend).plot_coloc(gwas, eqtl)
    assert PROBES[backend].marker_points(fig) == [(6, 3), (9, 4)]


def test_coloc_position_only_rejects_duplicates_even_without_correlation():
    gwas = pd.DataFrame({"pos": [100, 100], "p_gwas": [1e-6, 1e-9]})
    eqtl = pd.DataFrame({"pos": [100], "p_eqtl": [1e-4]})
    with pytest.raises(ValidationError, match="one row.*coordinate"):
        ColocPlotter().plot_coloc(
            gwas, eqtl, config=ColocConfig(show_correlation=False)
        )


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_coloc_one_sided_chromosome_is_normalized_and_non_null(backend):
    gwas = pd.DataFrame(
        {"chr": ["1", "chr1"], "pos": [100, 200], "p_gwas": [1e-6, 1e-9]}
    )
    eqtl = pd.DataFrame({"pos": [100, 200], "p_eqtl": [1e-3, 1e-4]})
    fig = ColocPlotter(backend=backend).plot_coloc(gwas, eqtl)
    assert PROBES[backend].marker_points(fig) == [(6, 3), (9, 4)]
    with pytest.raises(ValidationError, match="non-null chromosome"):
        ColocPlotter().plot_coloc(gwas.assign(chr=None), eqtl)


def test_coloc_cannot_highlight_a_lead_id_at_multiple_shared_coordinates():
    gwas = pd.DataFrame({"pos": [100, 200], "p_gwas": [1e-6, 1e-9], "rs": "same"})
    eqtl = pd.DataFrame({"pos": [100, 200], "p_eqtl": [1e-3, 1e-4]})
    with pytest.raises(ValidationError, match="lead_snp.*same.*multiple"):
        ColocPlotter().plot_coloc(gwas, eqtl, config=ColocConfig(lead_snp="same"))


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_coloc_matches_chromosome_and_position(coloc_gwas_df, eqtl_data, backend):
    gwas = coloc_gwas_df.assign(chr=1)
    eqtl = eqtl_data.assign(chr=["chr2", "chr1", "chr2", "chr2", "chr2"])
    fig = ColocPlotter(backend=backend).plot_coloc(gwas, eqtl)
    np.testing.assert_allclose(PROBES[backend].marker_points(fig), [[6, 5]])

    with pytest.raises(ValidationError, match="overlap"):
        ColocPlotter().plot_coloc(gwas, eqtl.assign(chr="chr2"))


@pytest.mark.parametrize(
    "positions", [[np.nan] * 3, [0, 1, 2], [1, 2.5, 3], [1, 2, np.inf]]
)
def test_coloc_rejects_invalid_absolute_positions(positions):
    gwas = pd.DataFrame({"chr": 1, "pos": positions, "p_gwas": [0.1, 0.01, 0.001]})
    eqtl = gwas.rename(columns={"p_gwas": "p_eqtl"})
    with pytest.raises(ValidationError, match="'pos'.*positive integers"):
        ColocPlotter().plot_coloc(gwas, eqtl)


@pytest.mark.parametrize("scoped", ["gwas", "eqtl"])
@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_coloc_one_sided_single_chromosome_matches_position(
    coloc_gwas_df, eqtl_data, scoped, backend
):
    plotter = ColocPlotter(backend=backend)
    probe = PROBES[backend]
    expected = plotter.plot_coloc(coloc_gwas_df, eqtl_data)
    gwas = coloc_gwas_df.assign(chr=1) if scoped == "gwas" else coloc_gwas_df
    eqtl = eqtl_data.assign(chr=1) if scoped == "eqtl" else eqtl_data
    fig = plotter.plot_coloc(gwas, eqtl)
    np.testing.assert_allclose(probe.marker_points(fig), probe.marker_points(expected))


@pytest.mark.parametrize("scoped", ["gwas", "eqtl"])
def test_coloc_rejects_one_sided_multi_chromosome(coloc_gwas_df, eqtl_data, scoped):
    chroms = [1, 1, 2, 2, 2]
    gwas = coloc_gwas_df.assign(chr=chroms) if scoped == "gwas" else coloc_gwas_df
    eqtl = eqtl_data.assign(chr=chroms) if scoped == "eqtl" else eqtl_data
    with pytest.raises(ValidationError, match="chromosome"):
        ColocPlotter().plot_coloc(gwas, eqtl)


def test_coloc_custom_chromosome_column_required_on_both(coloc_gwas_df, eqtl_data):
    gwas = coloc_gwas_df.assign(chrom=1)
    with pytest.raises(ValidationError, match="'chrom'"):
        ColocPlotter().plot_coloc(
            gwas, eqtl_data, config=ColocConfig(chrom_col="chrom")
        )


@pytest.fixture
def valid_df():
    return pd.DataFrame(
        {
            "rs": ["rs1", "rs2", "rs3"],
            "pos": [100, 200, 300],
            "p": [1e-8, 1e-5, 1e-3],
        }
    )


class TestValidateColocGwasDf:
    def test_valid_df_passes(self, valid_df):
        check(valid_df, coloc_plot_spec("GWAS DataFrame", pos_col="pos", p_col="p"))

    def test_valid_df_without_rs_col_passes(self, valid_df):
        check(valid_df, coloc_plot_spec("GWAS DataFrame", pos_col="pos", p_col="p"))

    def test_missing_pos_col_raises(self, valid_df):
        df = valid_df.drop(columns=["pos"])
        with pytest.raises(ValidationError, match="pos"):
            check(df, coloc_plot_spec("GWAS DataFrame", pos_col="pos", p_col="p"))

    def test_missing_p_col_raises(self, valid_df):
        df = valid_df.drop(columns=["p"])
        with pytest.raises(ValidationError, match="p"):
            check(df, coloc_plot_spec("GWAS DataFrame", pos_col="pos", p_col="p"))

    def test_non_numeric_pos_raises(self, valid_df):
        df = valid_df.copy()
        df["pos"] = ["a", "b", "c"]
        with pytest.raises(ValidationError):
            check(df, coloc_plot_spec("GWAS DataFrame", pos_col="pos", p_col="p"))

    def test_p_equal_one_passes(self, valid_df):
        """p=1 is the closed upper bound of a p-value; must not raise."""
        df = valid_df.copy()
        df.loc[0, "p"] = 1.0
        check(df, coloc_plot_spec("GWAS DataFrame", pos_col="pos", p_col="p"))


class TestValidateColocEqtlDf:
    def test_valid_df_passes(self, valid_df):
        check(valid_df, coloc_plot_spec("eQTL DataFrame", pos_col="pos", p_col="p"))

    def test_error_message_identifies_eqtl(self, valid_df):
        """eQTL-specific wrapper should name the eQTL DataFrame in errors."""
        df = valid_df.drop(columns=["p"])
        with pytest.raises(ValidationError, match="eQTL"):
            check(df, coloc_plot_spec("eQTL DataFrame", pos_col="pos", p_col="p"))


class TestValidateColocDfSharedHelper:
    """Covers coloc_plot_spec paths that are independent of the name."""

    def test_df_name_propagates_to_error(self, valid_df):
        """df_name must appear in raised error messages."""
        df = valid_df.drop(columns=["pos"])
        with pytest.raises(ValidationError, match="custom-name"):
            check(df, coloc_plot_spec("custom-name", pos_col="pos", p_col="p"))

    def test_empty_df_with_required_cols_passes(self):
        """An empty DataFrame that has the right columns is legal."""
        df = pd.DataFrame(
            {"pos": pd.Series(dtype="int64"), "p": pd.Series(dtype="float64")}
        )
        check(df, coloc_plot_spec("empty", pos_col="pos", p_col="p"))
