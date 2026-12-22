# src/pylocuszoom/_gene_source.py
"""The vocabulary both gene sources speak, in a leaf neither of them imports back.

``ensembl.py`` and ``ucsc.py`` each export one ``GeneSource`` constructor, and
``reference_genes.py`` picks between them. Holding the frame schema and the
value type here rather than in ``reference_genes.py`` is what lets the routing
module import its two sources at the top of the file instead of inside its
functions.
"""

from collections.abc import Callable
from dataclasses import dataclass
from typing import Hashable, NamedTuple, Union

import pandas as pd

# The frame schema both sources are contractually required to produce. The
# cache CSV round-trip depends on it: a column-less empty frame serialises to a
# one-byte file that pd.read_csv cannot parse back.
GENE_COLUMNS = (
    "chr",
    "start",
    "end",
    "gene_name",
    "strand",
    "gene_id",
    "biotype",
    "assembly",
)
EXON_COLUMNS = (
    "chr",
    "start",
    "end",
    "gene_name",
    "exon_id",
    "transcript_id",
    "assembly",
    "gene_id",
    "strand",
)

# An identifier such as "001" or "NA" is literal text in the source.
ANNOTATION_DTYPES: dict[Hashable, Union[str, type[str]]] = {
    column: "int64" if column in ("start", "end") else str
    for column in set(GENE_COLUMNS + EXON_COLUMNS)
}


def annotation_frame(records: list[dict], columns: tuple[str, ...]) -> pd.DataFrame:
    """Use the same text representation for source JSON nulls and empty CSV fields."""
    frame = pd.DataFrame(records, columns=columns)
    if frame.empty:
        return frame.astype({name: ANNOTATION_DTYPES[name] for name in columns})
    for column in columns:
        if ANNOTATION_DTYPES[column] is str:
            frame[column] = frame[column].astype("string").fillna("").astype(str)
    return frame


class GeneAnnotations(NamedTuple):
    """What a source returns for a region: the genes and their exons.

    Both sources answer from one request, so there is no reason for a caller
    to ask for one without the other.
    """

    genes: pd.DataFrame
    exons: pd.DataFrame


def empty_annotations() -> "GeneAnnotations":
    """Build the annotations for a region that has none, columns and all."""
    return GeneAnnotations(
        annotation_frame([], GENE_COLUMNS), annotation_frame([], EXON_COLUMNS)
    )


FetchFn = Callable[[str, int, int], GeneAnnotations]


@dataclass(frozen=True)
class GeneSource:
    """One gene-annotation source, parametrising the shared orchestration.

    Attributes:
        name: Cache leaf directory, e.g. ``"ensembl"`` or ``"ucsc"``.
        cache_species: Key the cache is partitioned by, e.g. the Ensembl
            species name or the UCSC genome name.
        build_token: Extra cache-key component. Ensembl serves every build of a
            species from one URL, so its entries have to be keyed by build. A
            UCSC genome already names one build, so its token instead marks
            how the entry was fetched, and changing it retires older entries.
        fetch: Fetch the annotations for (chrom, start, end). Always raises
            ``ReferenceAPIError`` on failure rather than returning empty
            frames.
        on_cache_hit: Inspect a frame reloaded from cache. Ensembl uses it to
            repeat its assembly-mismatch warning in a later session.
    """

    name: str
    cache_species: str
    build_token: str
    fetch: FetchFn
    on_cache_hit: Callable[[pd.DataFrame], None] = lambda cached: None
