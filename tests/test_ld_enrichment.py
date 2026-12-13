"""Reference LD lookup and failure policy for regional association inputs."""

import pandas as pd
import pytest

from pylocuszoom import (
    DisplayConfig,
    EqtlInput,
    FinemappingInput,
    LDConfig,
    LocusZoomPlotter,
    PanelInputs,
)
from pylocuszoom._ld_enrichment import enrich_with_ld
from pylocuszoom.config import RegionConfig
from pylocuszoom.exceptions import (
    EmptyLDOutputError,
    EQTLValidationError,
    FinemappingValidationError,
    LDUnavailableError,
)
from pylocuszoom.panels import AssociationInput

REGION = RegionConfig(chrom=1, start=1_000_000, end=2_000_000)
HEADER = "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n"


def _enrich(source):
    return enrich_with_ld(source, REGION, plink_path="/mock/plink", species=None)


@pytest.mark.parametrize("precomputed", [False, True])
def test_without_a_reference_ld_preserves_the_frame(tiny_regional_gwas_df, precomputed):
    data = tiny_regional_gwas_df
    if precomputed:
        data = data.assign(R2=[0.9, 1.0, 0.2])
    ld = LDConfig(ld_col="R2" if precomputed else None)
    source = AssociationInput(data, lead_index=1, ld=ld, label=None)
    assert _enrich(source) is source


def test_missing_lead_prevents_reference_ld(tiny_regional_gwas_df):
    ld = LDConfig(lead_pos=1_750_000, ld_reference_file="/unused")
    source = AssociationInput(tiny_regional_gwas_df, lead_index=None, ld=ld, label=None)
    with pytest.raises(LDUnavailableError, match="1750000"):
        _enrich(source)


def test_r2_is_assigned_to_matching_variant_ids(fake_plink, tiny_regional_gwas_df):
    bfile, plink_writes = fake_plink
    ld = LDConfig(lead_pos=1_500_000, ld_reference_file=bfile)
    source = AssociationInput(tiny_regional_gwas_df, lead_index=1, ld=ld, label=None)
    with plink_writes(
        HEADER + "1 1500000 rs2 1 1100000 rs1 0.9\n1 1500000 rs2 1 1900000 rs3 0.2\n"
    ):
        result = _enrich(source)
    assert result.ld_col == "R2"
    assert result.data["R2"].tolist() == [0.9, 1.0, 0.2]


def test_lookup_preserves_row_keys_and_duplicate_ids(fake_plink):
    bfile, plink_writes = fake_plink
    frame = pd.DataFrame({"rs": ["b", "a", "missing", "a"]}, index=[8, 3, 9, 5])
    original = frame.copy(deep=True)
    ld = LDConfig(lead_pos=1_500_000, ld_reference_file=bfile)
    source = AssociationInput(frame, lead_index=8, ld=ld, label="A")
    with plink_writes(HEADER + "1 1500000 b 1 1100000 a 0.5\n"):
        result = _enrich(source)
    expected = original.assign(R2=[1.0, 0.5, float("nan"), 0.5])
    assert result.lead_snp_id == "b"
    pd.testing.assert_frame_equal(result.data, expected)
    pd.testing.assert_frame_equal(frame, original)


def test_empty_ld_output_reaches_the_caller(fake_plink, tiny_regional_gwas_df):
    """The plotter decides to skip. This layer only raises."""
    bfile, plink_writes = fake_plink
    ld = LDConfig(lead_pos=1_500_000, ld_reference_file=bfile)
    source = AssociationInput(tiny_regional_gwas_df, lead_index=1, ld=ld, label=None)
    with plink_writes(HEADER), pytest.raises(EmptyLDOutputError):
        _enrich(source)


@pytest.mark.parametrize("column", ["gene", "effect_size"])
def test_duplicate_eqtl_role_fails_before_plink(
    column, fake_plink, tiny_regional_gwas_df
):
    prefix, plink_writes = fake_plink
    eqtl = pd.DataFrame(
        [[1, 1_100_000, 0.03, 0.2, 0.3]],
        columns=["chr", "pos", "p_value", column, column],
    )
    with plink_writes(HEADER) as run, pytest.raises(EQTLValidationError, match=column):
        LocusZoomPlotter(species=None, plink_path="/mock/plink").plot(
            tiny_regional_gwas_df,
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            ld=LDConfig(lead_pos=1_100_000, ld_reference_file=prefix),
            display=DisplayConfig(show_recombination=False),
            panels=PanelInputs(eqtl=EqtlInput(data=eqtl)),
        )
    run.assert_not_called()


def test_a_malformed_optional_panel_raises_before_plink_runs(
    fake_plink, small_regional_gwas_df, sample_finemapping_df
):
    """The optional panels validate their frames before LD reaches for PLINK."""
    bfile, plink_writes = fake_plink
    with (
        plink_writes(HEADER) as run,
        pytest.raises(FinemappingValidationError, match="credible"),
    ):
        LocusZoomPlotter(species=None, plink_path="/mock/plink").plot(
            small_regional_gwas_df,
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            ld=LDConfig(lead_pos=1_100_000, ld_reference_file=bfile),
            panels=PanelInputs(
                finemapping=FinemappingInput(
                    data=sample_finemapping_df, cs_col="credible"
                )
            ),
            display=DisplayConfig(show_recombination=False),
        )
    run.assert_not_called()
