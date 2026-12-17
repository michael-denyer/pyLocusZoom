# src/pylocuszoom/ucsc.py
"""UCSC REST API client for gene annotations on assemblies Ensembl has retired.

Ensembl serves one reference assembly per species and release 116 was the last
on the legacy REST platform, so CanFam3.1, CanFam4 and FelCat9 have no Ensembl
source at any URL; the archive REST hosts redirect to a help page rather than
serving data. UCSC still hosts all three, which is why gene tracks for those
builds come from here.

The track is ``ncbiRefSeq`` rather than ``ensGene`` because UCSC's ensGene
carries only stable IDs (ENSCAFG..., ENSFCAG...) in place of gene symbols, and
a gene track labelled with accession numbers is unreadable.

Frames match the shape ``ensembl.py`` returns, including the ``assembly``
column, so either source drops into the same plot.
"""

from typing import cast

from ._gene_source import (
    EXON_COLUMNS,
    GENE_COLUMNS,
    GeneAnnotations,
    GeneSource,
    annotation_frame,
)
from ._http import request_json
from .exceptions import UCSCAPIError, ValidationError
from .genome_build import GenomeBuild, resolve_build, ucsc_chrom
from .logging import logger
from .utils import normalize_chrom

UCSC_REST_URL = "https://api.genome.ucsc.edu"
UCSC_GENE_TRACK = "ncbiRefSeq"

# RefSeq accession prefixes for transcripts that code for protein.
_CODING_PREFIXES = ("NM_", "XM_")


def _ucsc_build(build: str | GenomeBuild) -> GenomeBuild:
    """Resolve a build that UCSC serves gene annotations for."""
    record = resolve_build(build)
    if record is None or record.ucsc_genome is None:
        raise ValidationError(f"UCSC serves no gene annotations for build {build!r}")
    return record


def _fetch_track(
    build: GenomeBuild, chrom: str | int, start: int, end: int
) -> list[dict]:
    """Fetch raw ncbiRefSeq transcript rows overlapping a region."""
    ucsc_name = ucsc_chrom(chrom, build)
    payload = request_json(
        f"{UCSC_REST_URL}/getData/track",
        {
            "genome": build.ucsc_genome,
            "track": UCSC_GENE_TRACK,
            "chrom": ucsc_name,
            "start": start - 1,
            "end": end,
        },
        error_cls=UCSCAPIError,
        service="UCSC",
    )
    rows = payload.get(UCSC_GENE_TRACK, [])
    # UCSC returns a chrom-keyed dict when the request spans the whole genome.
    if isinstance(rows, dict):
        rows = rows.get(ucsc_name, [])
    return rows


def _is_coding(row: dict) -> bool:
    """A gene codes for protein when any transcript accession is NM_/XM_."""
    return str(row.get("name", "")).startswith(_CODING_PREFIXES)


def _gene_record(row: dict, chrom_str: str, assembly: str, symbol: str) -> dict:
    """Seed a locus from the first overlapping transcript on this strand."""
    return {
        "chr": chrom_str,
        "start": int(row.get("txStart", 0)) + 1,
        "end": int(row.get("txEnd", 0)),
        "gene_name": symbol,
        "strand": row.get("strand", "+"),
        "gene_id": symbol,
        "biotype": "protein_coding" if _is_coding(row) else "non_coding",
        "assembly": assembly,
    }


def _transcript_exons(row: dict, gene: dict) -> list[dict]:
    """Copy the parent chosen for this transcript, including its fallback name."""
    starts = str(row.get("exonStarts", "")).strip(",")
    ends = str(row.get("exonEnds", "")).strip(",")
    if not starts or not ends:
        return []
    transcript = row.get("name") or ""
    return [
        {
            "chr": gene["chr"],
            "start": int(start) + 1,
            "end": int(end),
            "gene_name": gene["gene_name"],
            "exon_id": f"{transcript}_exon{index}",
            "transcript_id": transcript,
            "assembly": gene["assembly"],
            "gene_id": gene["gene_id"],
            "strand": gene["strand"],
        }
        for index, (start, end) in enumerate(zip(starts.split(","), ends.split(",")), 1)
    ]


def _annotations_from_rows(
    rows: list[dict], build: GenomeBuild, chrom_str: str, biotype: str
) -> GeneAnnotations:
    """Collapse overlapping transcripts of the same symbol and strand.

    The track has no separate stable gene identifier. In start order only the
    most recent locus for a symbol and strand can overlap the next transcript.
    """
    genes = []
    transcripts: list[tuple[dict, dict]] = []
    latest: dict[tuple[str, str], dict] = {}
    for row in sorted(rows, key=lambda r: (int(r["txStart"]), str(r.get("name", "")))):
        symbol = row.get("name2") or row.get("name")
        if not symbol:
            continue
        key = symbol, row.get("strand", "+")
        gene = latest.get(key)
        # UCSC starts are zero-based. A start equal to the previous exclusive
        # end belongs to a new locus.
        if gene is None or int(row["txStart"]) >= gene["end"]:
            gene = _gene_record(row, chrom_str, build.assembly_name, symbol)
            latest[key] = gene
            genes.append(gene)
        else:
            gene["end"] = max(gene["end"], int(row["txEnd"]))
            if _is_coding(row):
                gene["biotype"] = "protein_coding"
        transcripts.append((row, gene))

    if biotype:
        genes = [gene for gene in genes if gene["biotype"] == biotype]
    # Loci can share a symbol, and gene_id is the symbol, so keep exons by locus.
    kept = {id(gene) for gene in genes}
    exons = [
        exon
        for row, gene in transcripts
        if id(gene) in kept
        for exon in _transcript_exons(row, gene)
    ]
    logger.debug(f"Fetched {len(genes)} genes and {len(exons)} exons from UCSC")
    return GeneAnnotations(
        annotation_frame(genes, GENE_COLUMNS),
        annotation_frame(exons, EXON_COLUMNS),
    )


def fetch_track_frames(
    build: str | GenomeBuild,
    chrom: str | int,
    start: int,
    end: int,
    biotype: str = "protein_coding",
) -> GeneAnnotations:
    """Fetch the genes and exons for a region from one track request.

    ncbiRefSeq rows already carry ``exonStarts``/``exonEnds``, so the exons
    cost nothing beyond the genes.

    Args:
        build: Build UCSC serves genes for, as a record or a name such as
            ``"canFam3"`` or ``"CanFam3.1"``.
        chrom: Chromosome name or number. Codes UCSC spells differently,
            such as canine 39, are asked for by their UCSC name; the rows keep
            the caller's name.
        start: Region start position (1-based).
        end: Region end position (1-based).
        biotype: Gene biotype filter. ncbiRefSeq carries no finer biotypes
            than the accession prefix, so the only meaningful values are
            ``"protein_coding"`` (at least one NM_/XM_ transcript),
            ``"non_coding"`` (none), and None or "" to keep everything; any
            other value matches nothing.

    Returns:
        The region's annotations. UCSC coordinates are 0-based half-open
        and are converted to the 1-based inclusive convention Ensembl and the
        rest of pyLocusZoom use.

    Raises:
        ValidationError: If UCSC serves no gene annotations for the build.
        UCSCAPIError: If the API fails.
    """
    record = _ucsc_build(build)
    chrom_str = normalize_chrom(chrom)
    rows = _fetch_track(record, chrom_str, start, end)

    return _annotations_from_rows(rows, record, chrom_str, biotype)


def ucsc_source(build: str | GenomeBuild) -> GeneSource:
    """Build the GeneSource for one build UCSC serves genes for."""
    record = _ucsc_build(build)
    return GeneSource(
        name="ucsc",
        # _ucsc_build rejects a build with no UCSC genome.
        cache_species=cast(str, record.ucsc_genome),
        # Earlier requests omitted features ending on the first requested base.
        build_token="inclusive-region",
        fetch=lambda chrom, start, end: fetch_track_frames(record, chrom, start, end),
    )
