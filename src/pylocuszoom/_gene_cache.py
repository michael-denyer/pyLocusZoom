# src/pylocuszoom/_gene_cache.py
"""Disk cache for fetched gene annotations, shared by the reference sources.

Both ``ensembl.py`` and ``ucsc.py`` cache the same shape of result under the
same rules, so key derivation and the CSV archive round-trip live here
rather than once per client. Each source owns its own cache root, so a region fetched from
Ensembl and the same region fetched from UCSC never collide.

One archive contains both frames and is published with one replacement. Legacy
CSV pairs are misses because they cannot prove both frames belong together.
"""

import hashlib
import io
import re
from pathlib import Path
from zipfile import ZIP_STORED, BadZipFile, ZipFile
from zlib import error as ZlibError

import pandas as pd

from ._gene_source import ANNOTATION_DTYPES, GeneAnnotations
from ._http import staged_path
from .exceptions import ValidationError
from .logging import logger
from .utils import _platform_cache_base, normalize_chrom

# Generous cap (100 MiB) on an uncompressed CSV member in a gene cache archive.
# Ensembl/UCSC queries cover at most 5 Mb (~tens to hundreds of KB of CSV), so
# anything larger indicates a corrupted or crafted archive (zip bomb).
_MAX_CACHE_MEMBER_BYTES = 100 * 1024 * 1024
_CACHE_ENTRY_NAME = re.compile(
    r"annotations_[0-9a-f]{16}\.zip|(?:genes|exons)_[0-9a-f]{16}\.csv"
)


class _OversizedCacheMemberError(Exception):
    """Raised when a cached ZIP member exceeds ``_MAX_CACHE_MEMBER_BYTES``."""


def cache_root(source: str) -> Path:
    """Get the cache directory for one reference source.

    Shares the platform cache base with recombination maps (see
    ``utils._platform_cache_base``), so ``$XDG_CACHE_HOME`` is honored on macOS
    and Linux and Databricks routes to ``/dbfs/FileStore/reference_data``.

    Args:
        source: Source leaf directory, e.g. ``"ensembl"`` or ``"ucsc"``.

    Returns:
        Path to the cache directory. It is not created here: only a write
        creates it, so a read-only cache base costs the cache and not the
        genes.
    """
    return _platform_cache_base() / source


def safe_species_dir(cache_dir: Path, species: str) -> Path:
    """Resolve a species subdirectory and validate it stays within cache_dir.

    Prevents path traversal from untrusted species strings (e.g. ``"../../etc"``
    would escape the cache root).

    Args:
        cache_dir: Root cache directory.
        species: Resolved species name, already mapped through its source's
            alias table.

    Returns:
        Resolved Path to the species subdirectory.

    Raises:
        ValidationError: If the resolved path escapes cache_dir.
    """
    species_dir = (cache_dir / species).resolve()
    if not species_dir.is_relative_to(cache_dir.resolve()):
        raise ValidationError(
            f"Invalid species name: {species!r} (resolved path escapes cache directory)"
        )
    return species_dir


def cache_key(
    species: str,
    chrom: str,
    start: int,
    end: int,
    build_token: str = "",
) -> str:
    """Generate the cache key for a region.

    The build token is part of the key so two plots of the same region under
    different builds never share an entry. Including it also orphans every
    entry written before builds were tracked, whose assembly is unknowable.
    """
    # Earlier archives discarded exon parent IDs and cannot recover them.
    key_str = f"v2_{species}_{chrom}_{start}_{end}_{build_token}"
    return hashlib.md5(key_str.encode(), usedforsecurity=False).hexdigest()[:16]


def _entry_file(
    cache_dir: Path,
    species: str,
    chrom: str | int,
    start: int,
    end: int,
    build_token: str,
) -> Path:
    """Resolve the single archive holding a complete cache entry."""
    key = cache_key(species, normalize_chrom(chrom), start, end, build_token)
    species_dir = safe_species_dir(cache_dir, species)
    return species_dir / f"annotations_{key}.zip"


def _read_zip_csv(
    archive: ZipFile, member_name: str, *, max_bytes: int | None = None
) -> pd.DataFrame:
    """Read an uncompressed CSV member from ``archive``, enforcing ``max_bytes``.

    Only ``ZIP_STORED`` members (what ``save_annotations`` writes) with
    matching stored and declared sizes are accepted before opening the member,
    preventing pre-limit decompression (e.g. BZIP2/LZMA zip bombs).
    """
    limit = _MAX_CACHE_MEMBER_BYTES if max_bytes is None else max_bytes
    info = archive.getinfo(member_name)
    if info.compress_type != ZIP_STORED:
        raise BadZipFile(
            f"Cache member {member_name!r} uses unsupported compression "
            f"{info.compress_type}; expected ZIP_STORED"
        )
    if info.compress_size != info.file_size:
        raise BadZipFile(
            f"Cache member {member_name!r} stored size {info.compress_size} does not "
            f"match declared size {info.file_size}"
        )
    if info.file_size > limit:
        raise _OversizedCacheMemberError(
            f"Cache member {member_name!r} declared size {info.file_size} exceeds "
            f"limit of {limit} bytes"
        )
    with archive.open(info) as stream:
        raw = stream.read(limit + 1)
    if len(raw) > limit:
        raise _OversizedCacheMemberError(
            f"Cache member {member_name!r} read size exceeds limit of {limit} bytes"
        )
    try:
        return pd.read_csv(
            io.BytesIO(raw), dtype=ANNOTATION_DTYPES, keep_default_na=False
        )
    except (ValueError, OverflowError) as exc:
        raise pd.errors.ParserError(
            f"Invalid annotation data in {member_name}"
        ) from exc


def load_annotations(
    cache_dir: Path,
    species: str,
    chrom: str | int,
    start: int,
    end: int,
    build_token: str = "",
) -> GeneAnnotations | None:
    """Load both frames from one published archive, or return None on a miss."""
    entry = _entry_file(cache_dir, species, chrom, start, end, build_token)
    try:
        with ZipFile(entry) as archive:
            result = GeneAnnotations(
                _read_zip_csv(archive, "genes.csv"),
                _read_zip_csv(archive, "exons.csv"),
            )
        logger.debug(f"Cache hit: {entry}")
        return result
    except FileNotFoundError:
        return None
    except (
        OSError,
        BadZipFile,
        EOFError,
        RuntimeError,  # Encrypted entries and unsupported ZIP compression.
        ZlibError,
        KeyError,
        UnicodeDecodeError,
        _OversizedCacheMemberError,
        pd.errors.ParserError,
        pd.errors.EmptyDataError,
    ) as e:
        logger.warning(f"Corrupt cache file for {entry}, ignoring: {e}")
        return None


def save_annotations(
    annotations: GeneAnnotations,
    cache_dir: Path,
    species: str,
    chrom: str | int,
    start: int,
    end: int,
    build_token: str = "",
) -> None:
    """Publish a complete entry, leaving the old entry intact on failure."""
    entry = _entry_file(cache_dir, species, chrom, start, end, build_token)
    try:
        entry.parent.mkdir(parents=True, exist_ok=True)
        with (
            staged_path(entry) as partial,
            ZipFile(partial, "w", compression=ZIP_STORED) as archive,
        ):
            with archive.open("genes.csv", "w") as genes:
                annotations.genes.to_csv(genes, index=False)
            with archive.open("exons.csv", "w") as exons:
                annotations.exons.to_csv(exons, index=False)
        logger.debug(f"Cached annotations to: {entry}")
    except OSError as e:
        logger.warning(f"Failed to write gene cache {entry}: {e}")


def clear_cache(cache_dir: Path, species: str | None = None) -> int:
    """Delete cached gene files, optionally for one species only.

    Args:
        cache_dir: Cache directory to clear.
        species: If given, only this resolved species subdirectory is cleared.

    Returns:
        Number of files deleted.
    """
    if not cache_dir.is_dir():
        return 0

    if species is not None:
        directory = cache_dir.resolve() / species
        if directory != safe_species_dir(cache_dir, species):
            return 0
        search_dirs = [directory]
    else:
        search_dirs = cache_dir.iterdir()

    deleted = 0
    for directory in search_dirs:
        if directory.is_symlink() or not directory.is_dir():
            continue
        entries = [
            path
            for path in directory.glob("*")
            if _CACHE_ENTRY_NAME.fullmatch(path.name)
            and not path.is_symlink()
            and path.is_file()
        ]
        for cache_file in entries:
            try:
                cache_file.unlink()
                deleted += 1
            except OSError as e:
                logger.warning(f"Failed to delete {cache_file}: {e}")
    return deleted
