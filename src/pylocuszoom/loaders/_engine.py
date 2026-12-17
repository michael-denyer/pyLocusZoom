"""The table-driven engine every tabular loader runs through.

Most loaders share one shape: read a delimited file, rename source columns to
standard names, log a count, then validate. :class:`LoaderSpec` captures the
parts that differ between formats, and :func:`_load_tabular` is the single
engine that runs the shared steps. A new static format is one ``LoaderSpec``
constant plus a thin wrapper in the family module, not another copy-pasted
function body.
"""

from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from shutil import copyfileobj
from tempfile import SpooledTemporaryFile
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
        literal_columns: Additional text fields to preserve by source name or position.
    """

    log_fmt: str
    read: dict[str, Any] = field(default_factory=dict)
    schema: Optional[ColumnSpec] = None
    col_map: dict[str, str] = field(default_factory=dict)
    col_candidates: dict[str, tuple[str, ...]] = field(default_factory=dict)
    transform: Optional[Callable[[pd.DataFrame, dict[str, str]], pd.DataFrame]] = None
    gene_filter: Optional[str] = None
    clean_chrom: bool = False
    literal_columns: tuple[str | int, ...] = ()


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


@contextmanager
def _rewindable(source):
    """Keep header inspection compatible with pipes, spilling large streams to disk."""
    if isinstance(source, (str, Path)):
        path = Path(source)
        if path.is_fifo() or path.is_char_device():
            with path.open("rb") as stream, _rewindable(stream) as handle:
                yield handle
            return
    if not hasattr(source, "read") or (
        hasattr(source, "seekable") and source.seekable()
    ):
        yield source
        return
    text = isinstance(source.read(0), str)
    with SpooledTemporaryFile(
        max_size=8 * 1024**2,
        mode="w+t" if text else "w+b",
        encoding="utf-8" if text else None,
    ) as stream:
        copyfileobj(source, stream)
        stream.seek(0)
        yield stream


def _check_header(filepath: Any, options: dict[str, Any]) -> None:
    """Read the header as data so pandas cannot disguise repeated names as X.1."""
    if options.get("header", "infer") is None:
        return
    # Use the same delimiter, quoting, compression and comment handling as the
    # data pass. Restore open streams to their original position, not byte zero.
    offset = filepath.tell() if hasattr(filepath, "tell") else None
    header_options: dict[str, Any] = {**options, "header": None}
    try:
        row = pd.read_csv(
            filepath, **header_options, nrows=1, dtype=str, na_filter=False
        ).iloc[0]
    finally:
        if offset is not None:
            filepath.seek(offset)
    duplicates = row[row.duplicated()].unique()
    if len(duplicates):
        raise LoaderValidationError(
            f"File has duplicate column names: {duplicates.tolist()}"
        )


def _load_tabular(
    filepath: Union[str, Path],
    spec: LoaderSpec,
    *,
    gene: Optional[str] = None,
    **out_cols: str,
) -> pd.DataFrame:
    """Load a tabular file per ``spec``: read, map, rename, transform, validate."""
    text_columns = {
        *spec.literal_columns,
        Canonical.RS,
        *spec.col_candidates.get(Canonical.RS, ()),
        *(source for source, target in spec.col_map.items() if target == Canonical.RS),
    }
    # Byte values bypass pandas' text NA matching in converter output. Decode
    # after parsing so literal names like "NA" survive without changing numeric NA.
    converters = {column: str.encode for column in text_columns}
    with _rewindable(filepath) as source:
        _check_header(source, spec.read)
        df = pd.read_csv(source, converters=converters, **spec.read)
    for column in text_columns.intersection(df.columns):
        values = df[column]
        df[column] = values.str.decode("utf-8").mask(values == b"")

    roles = {src: dst for src, dst in spec.col_map.items() if src in df}

    for target, candidates in spec.col_candidates.items():
        match = _first_present(df, candidates)
        if match is not None:
            roles[match] = target

    df = _rename_unique(
        df, {src: _resolve(dst, out_cols) for src, dst in roles.items()}
    )
    for role, name in out_cols.items():
        if role not in roles.values() and name in df:
            raise LoaderValidationError(
                f"{role}={name!r} would reinterpret an unrelated column"
            )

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
