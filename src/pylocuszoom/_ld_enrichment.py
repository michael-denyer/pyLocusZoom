"""LD enrichment for regional association plots."""

from dataclasses import replace
from typing import Optional

from .config import RegionConfig
from .exceptions import LDUnavailableError
from .ld import calculate_ld
from .logging import logger
from .panels.association import AssociationInput
from .species import Species


def enrich_with_ld(
    source: AssociationInput,
    region: RegionConfig,
    *,
    plink_path: Optional[str],
    species: Optional[Species],
) -> AssociationInput:
    """Map reference LD by SNP ID, leaving row keys and caller data intact.

    A reference and precomputed LD are mutually exclusive at config intake.
    A requested reference needs a surviving lead. Only the plotter decides
    whether to draw without LD when it is unavailable.

    Raises:
        LDUnavailableError: If no lead row survives or PLINK returns duplicate IDs.
        EmptyLDOutputError: If PLINK finds no LD pairs for the lead.
        PlinkError: If PLINK is missing or fails.
    """
    reference = source.ld.ld_reference_file
    if reference is None:
        return source
    if source.lead_index is None:
        raise LDUnavailableError(
            f"No plottable lead SNP at position {source.ld.lead_pos}"
        )

    lead_snp_id = source.lead_snp_id
    if lead_snp_id is None:
        raise LDUnavailableError("The selected lead SNP has no ID for reference LD")
    logger.debug(f"Calculating LD for lead SNP {lead_snp_id}")
    ld_df = calculate_ld(
        bfile_path=reference,
        lead_snp=lead_snp_id,
        window_kb=max((region.end - region.start) // 1000, 500),
        plink_path=plink_path,
        species=species,
    )
    lookup = ld_df.set_index("SNP")["R2"]
    return replace(
        source, data=source.data.assign(R2=source.data[source.rs_col].map(lookup))
    )
