"""The table-driven engine every tabular loader runs through.

Most loaders share one shape: read a delimited file, rename source columns to
standard names, log a count, then validate. :class:`LoaderSpec` captures the
parts that differ between formats, and :func:`_load_tabular` is the single
engine that runs the shared steps. A new static format is one ``LoaderSpec``
constant plus a thin wrapper in the family module, not another copy-pasted
function body.
"""

from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional, Union

import pandas as pd

from ..exceptions import LoaderValidationError
from ..logging import logger
from ..schemas import Canonical
from ..utils import normalize_chrom_series
from ..validation import ColumnSpec, check

# Output-column tokens: a spec target equal to one of the `**out_cols` keys
# passed by the wrapper (the fine-mapping loaders' `cs_col`) is substituted with
# the caller's chosen name; any other target is used literally.


@dataclass(frozen=True)
class LoaderSpec:
    """Declarative description of how to load one tabular file format.

    Attributes:
        log_fmt: Debug log template; ``{n}`` is filled with the row count.
        read: Keyword arguments forwarded to ``pandas.read_csv``.
        schema: Validation to run after mapping. None skips validation for a
            format that carries nothing checkable.
        col_map: Static ``source -> target`` renames. Targets may be tokens.
        col_candidates: ``target -> candidates``; first present candidate maps to
            the (possibly token) target. Replaces hand-rolled first-match loops.
        transform: Optional ``(df, out_cols) -> df`` applied after renaming, for
            format-specific reshaping (e.g. credible-set assignment).
        gene_filter: ``"contains"`` or ``"exact"`` to enable eQTL gene filtering.
        clean_chrom: Strip a ``chr`` prefix from the ``chr`` column.
    """

    log_fmt: str
    read: dict[str, Any] = field(default_factory=dict)
    schema: Optional[ColumnSpec] = None
    col_map: dict[str, str] = field(default_factory=dict)
    col_candidates: dict[str, tuple[str, ...]] = field(default_factory=dict)
    transform: Optional[Callable[[pd.DataFrame, dict[str, str]], pd.DataFrame]] = None
    gene_filter: Optional[str] = None
    clean_chrom: bool = False


def _resolve(target: str, out_cols: dict[str, str]) -> str:
    """Substitute an output-column token, or return the literal target."""
    return out_cols.get(target, target)


def _first_present(df: pd.DataFrame, candidates: tuple[str, ...]) -> Optional[str]:
    """Return the first candidate column present in ``df``, else None."""
    for col in candidates:
        if col in df.columns:
            return col
    return None


def _filter_gene(df: pd.DataFrame, gene: str, spec: LoaderSpec) -> pd.DataFrame:
    """Filter eQTL rows to a gene by substring ("contains") or exact match."""
    if spec.gene_filter == "contains":
        identifiers = df.filter(items=("gene", *spec.col_candidates.get("gene", ())))
        matches = identifiers.apply(
            lambda column: column.astype("string").str.contains(
                gene, case=False, na=False, regex=False
            )
        )
        return df[matches.any(axis="columns")]
    return df[df["gene"] == gene]


def _rename_unique(df: pd.DataFrame, mapping: dict[str, str]) -> pd.DataFrame:
    """Resolve all names together, including columns we leave untouched."""
    sources: dict[str, str] = {}
    for source in df.columns:
        target = mapping.get(source, source)
        if target in sources:
            raise LoaderValidationError(
                f"Columns {sources[target]!r} and {source!r} both map to {target!r}"
            )
        sources[target] = source
    return df.rename(columns=mapping)


def _load_tabular(
    filepath: Union[str, Path],
    spec: LoaderSpec,
    *,
    gene: Optional[str] = None,
    **out_cols: str,
) -> pd.DataFrame:
    """Load a tabular file per ``spec``: read, map, rename, transform, validate."""
    id_columns = {
        Canonical.RS,
        *spec.col_candidates.get(Canonical.RS, ()),
        *(source for source, target in spec.col_map.items() if target == Canonical.RS),
    }
    # Byte values bypass pandas' text NA matching in converter output. Decode
    # after parsing so literals such as "NA" survive only in variant ID columns.
    converters = {column: str.encode for column in id_columns}
    df = pd.read_csv(filepath, converters=converters, **spec.read)
    for column in id_columns.intersection(df.columns):
        values = df[column]
        df[column] = values.str.decode("utf-8").mask(values == b"")

    col_map = {src: _resolve(dst, out_cols) for src, dst in spec.col_map.items()}

    for target, candidates in spec.col_candidates.items():
        match = _first_present(df, candidates)
        if match is not None:
            col_map[match] = _resolve(target, out_cols)

    df = _rename_unique(df, col_map)

    if spec.transform is not None:
        df = spec.transform(df, out_cols)

    if spec.gene_filter is not None and gene is not None and "gene" in df.columns:
        df = _filter_gene(df, gene, spec)

    if spec.clean_chrom and "chr" in df.columns:
        df["chr"] = normalize_chrom_series(df["chr"])

    logger.debug(spec.log_fmt.format(n=len(df)))
    if spec.schema is not None:
        check(df, spec.schema)
    return df
