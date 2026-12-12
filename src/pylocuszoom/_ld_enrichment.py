"""LD enrichment for regional association plots."""

from typing import Optional

import pandas as pd

from .exceptions import LDUnavailableError
from .ld import calculate_ld
from .logging import logger
from .species import Species
from .utils import _unused_column_name


def enrich_with_ld(
    df: pd.DataFrame,
    *,
    reference_file: Optional[str],
    lead_index: Optional[int],
    ld_col: Optional[str],
    rs_col: Optional[str],
    start: int,
    end: int,
    plink_path: Optional[str],
    species: Optional[Species],
    protected_columns: tuple[Optional[str], ...] = (),
) -> tuple[pd.DataFrame, Optional[str]]:
    """Assign LD values by SNP ID without changing the selected rows or their index.

    ``lead_index`` identifies a row already selected at the regional boundary.
    The helper never infers a variant ID from a potentially ambiguous position.
    The regional boundary has already required ``rs_col`` whenever
    ``reference_file`` is set. The computed values replace any existing
    ``R2`` column unless ``protected_columns`` names it in another role.

    Raises:
        LDUnavailableError: If PLINK's output names a variant id twice.
        EmptyLDOutputError: If PLINK finds no LD pairs for the lead.
        PlinkError: If PLINK is missing or fails.
    """
    if not reference_file or lead_index is None or ld_col is not None:
        return df, ld_col

    lead_snp_id = df.at[lead_index, rs_col]
    logger.debug(f"Calculating LD for lead SNP {lead_snp_id}")
    ld_df = calculate_ld(
        bfile_path=reference_file,
        lead_snp=lead_snp_id,
        window_kb=max((end - start) // 1000, 500),
        plink_path=plink_path,
        species=species,
    )

    lookup = ld_df.set_index("SNP")["R2"]
    if not lookup.index.is_unique:
        raise LDUnavailableError("PLINK output contains duplicate SNP ids")
    computed_col = (
        _unused_column_name(df.columns, "R2") if "R2" in protected_columns else "R2"
    )
    return df.assign(**{computed_col: df[rs_col].map(lookup)}), computed_col
