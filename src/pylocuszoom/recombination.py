"""Recombination rate overlay and data management.

Provides:
- Recombination rate overlay for regional plots
- Download and loading of species-specific recombination maps
- Liftover of the maps through the chains registered on their GenomeBuild
"""

import io
import os
import re
import shutil
import tarfile
import tempfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import IO, Optional, Union, cast

import numpy as np
import pandas as pd

from ._http import stream_file
from ._liftover import CoordinateLifter, chain_lifter, describe_drops, liftover_region
from .exceptions import DataDownloadError, RecombinationMapNotFound, ValidationError
from .genome_build import GENOME_BUILDS, GenomeBuild, assembly_token, resolve_build
from .logging import logger
from .species import Species, resolve_species
from .utils import _platform_cache_base, normalize_chrom

CANINE_MAP_FILENAMES = frozenset(f"chr{chrom}_recomb.tsv" for chrom in range(1, 39))

# Data sources by species
CANINE_RECOMB_URL = (
    "https://raw.githubusercontent.com/cflerin/dog_recombination/"
    "c2bcbbca910c8c9b7f00175c98708fee99a6436b/dog_genetic_maps.tar.gz"
)


@dataclass(frozen=True)
class RecombSource:
    """Where one species' built-in recombination maps come from.

    Everything that varies between species lives here, so
    ``download_recombination_maps`` has no species-specific branch and a second
    species is one more row rather than a second downloader.

    Attributes:
        species: Canonical Species.key this source serves.
        url: Archive holding the published map set.
        sha256: Expected SHA-256 of the compressed archive.
        archive_glob: Glob selecting regular map members inside the
            archive. It picks one map per chromosome when the archive
            ships several (the canine archive has average, female and
            male maps); chrom_pattern then names the chromosome.
        chrom_pattern: Regex anchored at the start of a matched file's stem
            whose first group is the chromosome name. A matched file this
            does not parse is a DataDownloadError, not a file to skip: the
            old four-stage string peel turned an unrecognised name into a
            silent chr_recomb.tsv.
        filenames: The complete map set. A directory holding exactly these is
            a cache hit; anything else is downloaded again.
        native_build: Key of the GenomeBuild the published maps are in. Its
            ``liftover_chains`` name the builds the maps can be lifted to;
            other non-native builds are unavailable.
    """

    species: str
    url: str
    sha256: str
    archive_glob: str
    chrom_pattern: str
    filenames: frozenset[str]
    native_build: str


CANINE_SOURCE = RecombSource(
    species="canine",
    url=CANINE_RECOMB_URL,
    sha256="585afb424615e2fb0825d807db0b10fe1c797a6dbb804ecbb3fef5e8387d194f",
    archive_glob="chr*_average_*.txt",
    chrom_pattern=r"chr(\d+|X|Y|MT)(?:_|$)",
    filenames=CANINE_MAP_FILENAMES,
    native_build="canfam3",
)

# A species absent from here has no built-in maps and supplies its own.
RECOMB_SOURCES: dict[str, RecombSource] = {CANINE_SOURCE.species: CANINE_SOURCE}


_CANONICAL_RECOMB_HEADER = "chr\tpos\trate\tcM\n"
_KNOWN_HEADER_TOKENS = frozenset(
    {"chr", "chrom", "chromosome", "pos", "position", "bp"}
)


def ensure_recomb_header(content: str, source_name: str) -> str:
    r"""Return content with a canonical header row, prepending one if absent.

    A numeric first token means the first row is data, so a
    ``chr\tpos\trate\tcM`` header is prepended. A non-numeric first token must be
    one of the known header names; anything else (e.g. ``<html>`` from a
    corrupted mirror or an HTTP error body) is rejected rather than silently
    treated as a header.

    Args:
        content: Raw text of a recombination map file.
        source_name: Source file name, used in the error message.

    Returns:
        The content, with a header row prepended if it was missing.

    Raises:
        DataDownloadError: If the first token is non-numeric and not a known
            header.
    """
    lines = content.strip().split("\n")
    first_token = lines[0].split()[0] if lines[0].split() else ""
    normalised_token = first_token.lstrip("#").lower()
    try:
        float(first_token)
        has_header = False
    except ValueError:
        if normalised_token not in _KNOWN_HEADER_TOKENS:
            raise DataDownloadError(
                f"Unrecognised first token {first_token!r} in recombination "
                f"map {source_name}; refusing to treat as header. The "
                f"downloaded archive may be corrupted."
            )
        has_header = True
    if not has_header:
        content = _CANONICAL_RECOMB_HEADER + content
    return content


def get_default_data_dir() -> Path:
    """Get default directory for recombination map data.

    Returns the shared platform cache root (see ``_platform_cache_base``) with
    the ``recombination_maps`` leaf appended:
    - macOS/Linux: ~/.cache/pylocuszoom/recombination_maps (or $XDG_CACHE_HOME)
    - Windows: %LOCALAPPDATA%/pylocuszoom/recombination_maps
    - Databricks: /dbfs/FileStore/reference_data/recombination_maps
    """
    return _platform_cache_base() / "recombination_maps"


def _resolve_map_dir(data_dir: str | Path | None) -> Path:
    """Return the directory recombination maps live in, defaulting to the cache."""
    return get_default_data_dir() if data_dir is None else Path(data_dir)


def _has_complete_maps(path: Path, source: RecombSource) -> bool:
    """Return whether path contains exactly this source's map set."""
    if not path.exists():
        return False
    present = {map_path.name for map_path in path.glob("chr*_recomb.tsv")}
    return present == source.filenames


def _holds_only_maps(path: Path, source: RecombSource) -> bool:
    """Return whether every file in path has the name of one of this source's maps.

    Publishing into an existing directory deletes any other ``chr*_recomb.tsv``
    and leaves unrelated files alone, so this refuses both: the first would be
    lost, and the second make path something other than a map directory. A
    caller's own file with a map's name cannot be told from a map.

    The answer comes from one listing of the directory, so a concurrent writer
    replacing a legacy symlink cannot change it part-way. A path or an entry
    that is gone holds nothing; a path that is not a directory never holds
    only maps.
    """
    try:
        with os.scandir(path) as entries:
            return all(
                entry.name in source.filenames
                and (entry.is_file() or not os.path.lexists(entry.path))
                for entry in entries
            )
    except FileNotFoundError:
        return True
    except NotADirectoryError:
        return False


def _publish_map_generation(
    staging_dir: Path, output_path: Path, source: RecombSource
) -> Path:
    """Install a complete map set without the directory ever going missing.

    An absent target receives the staging directory in one rename. A target
    that exists (a set being refreshed, a damaged set, or one a concurrent
    writer installed first) keeps its directory while each map file is
    swapped in with one ``os.replace``, so a reader finds the old file or the
    new one, never a gap. Nothing is moved aside, so nothing can be left
    behind, and a writer that loses the race to another still succeeds. The
    map set for a source URL never changes, so interleaved writers converge
    on the same files. Replacing an older release's symlink is the exception:
    a reader between its unlink and the rename finds no maps.
    ``specs/tla/RecombPublish.tla`` models these claims.
    """
    if not _has_complete_maps(staging_dir, source):
        raise DataDownloadError(
            f"Downloaded recombination archive does not contain the complete "
            f"{source.species} map set ({len(source.filenames)} chromosome files)"
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.is_symlink():
        # Older releases published behind a symlink; its target is not ours.
        try:
            output_path.unlink()
        except OSError:
            # A concurrent writer removed it first and may have published.
            if output_path.is_symlink():
                raise
    try:
        os.rename(staging_dir, output_path)
        return output_path
    except OSError:
        if not output_path.is_dir():
            raise
    for name in sorted(source.filenames):
        os.replace(staging_dir / name, output_path / name)
    for stray in output_path.glob("chr*_recomb.tsv"):
        if stray.name not in source.filenames:
            stray.unlink(missing_ok=True)
    return output_path


def _stage_archive(tar_path: Path, source: RecombSource, staging: Path) -> None:
    """Read regular map members into canonical files without extracting paths."""
    pattern = re.compile(source.chrom_pattern, re.IGNORECASE)
    seen = set()
    try:
        with tarfile.open(tar_path, "r:gz") as archive:
            for member in archive:
                name = PurePosixPath(member.name)
                if name.is_absolute() or ".." in name.parts:
                    raise DataDownloadError(
                        f"Archive contains unsafe member {member.name!r}"
                    )
                if member.isdir():
                    continue
                if not member.isfile():
                    raise DataDownloadError(
                        f"Archive member {member.name!r} is not a regular file"
                    )
                if not name.match(source.archive_glob):
                    continue
                match = pattern.match(name.stem)
                if match is None:
                    raise DataDownloadError(
                        f"Recombination map {name.name!r} does not name a chromosome; "
                        f"expected a stem matching {source.chrom_pattern!r}"
                    )
                filename = f"chr{match.group(1)}_recomb.tsv"
                if filename not in source.filenames:
                    raise DataDownloadError(f"Unexpected chromosome map {name.name!r}")
                if filename in seen:
                    raise DataDownloadError(f"Duplicate chromosome map {filename!r}")
                seen.add(filename)
                with (
                    # extractfile returns None only for members that are not files.
                    io.TextIOWrapper(
                        cast(IO[bytes], archive.extractfile(member)), encoding="utf-8"
                    ) as body,
                    (staging / filename).open("w", encoding="utf-8") as output,
                ):
                    output.write(ensure_recomb_header(body.readline(), member.name))
                    shutil.copyfileobj(body, output)
    except (tarfile.TarError, UnicodeDecodeError) as e:
        raise DataDownloadError(
            f"Downloaded recombination archive from {source.url} is not a valid tar.gz map set: {e}"
        ) from e
    if not seen:
        raise DataDownloadError(
            f"Could not find chromosome map files matching "
            f"{source.archive_glob!r} in archive from {source.url}"
        )


def download_recombination_maps(source: RecombSource, output_path: Path) -> Path:
    """Download, extract and publish one source's complete map set.

    Unconditional: the caller owns the cache-hit decision. Everything is
    written into a temporary directory and published only once the set is
    complete (see ``_publish_map_generation``), so a failed download or a
    bad archive cannot leave a partial set behind that a later cache check
    would accept.

    Args:
        source: Source to download.
        output_path: Directory the complete map set is published to.

    Returns:
        ``output_path``.

    Raises:
        DataDownloadError: If the download fails, the archive is corrupt,
            incomplete, or not a recombination map set, or the maps cannot be
            written.
    """
    logger.info(f"Downloading {source.species} recombination maps...")
    logger.debug(f"Source: {source.url}")

    try:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=output_path.parent) as tmpdir:
            tmp = Path(tmpdir)
            archive = tmp / "maps.tar.gz"
            stream_file(
                source.url, archive, desc="Recombination maps", sha256=source.sha256
            )
            logger.debug(f"Downloaded {archive.stat().st_size / 1024:.1f} KB")

            staging = tmp / "_staging"
            staging.mkdir()
            _stage_archive(archive, source, staging)
            _publish_map_generation(staging, output_path, source)
    except OSError as e:
        raise DataDownloadError(
            f"Could not write recombination maps to {output_path}: {e}"
        ) from e

    logger.info(f"Recombination maps saved to: {output_path}")
    return output_path


def download_canine_recombination_maps(
    output_dir: Optional[str] = None,
    force: bool = False,
) -> Path:
    """Download canine recombination rate maps from Campbell et al. 2016.

    Downloads from: https://github.com/cflerin/dog_recombination

    Data is in CanFam3.1 coordinates with columns:
    - chr: Chromosome number
    - pos: Physical position (bp)
    - rate: Recombination rate (cM/Mb)
    - cM: Cumulative genetic distance (centiMorgans)

    Args:
        output_dir: Directory to save maps. Uses platform cache if None. It
            must be new, empty or hold only files with the canine maps' names.
            Publishing into an existing directory replaces the canine map
            files and deletes any other ``chr*_recomb.tsv``, so a directory
            holding one is refused, and one holding unrelated files is
            refused as not a map directory. A file of yours with a canine
            map's name cannot be told from a map and is overwritten.
        force: Re-download even if files exist.

    Returns:
        Path to the directory containing recombination map files.

    Raises:
        DataDownloadError: If the download fails or the archive is corrupt,
            incomplete, or not a recombination map set.
        ValidationError: If output_dir holds anything besides files with
            the canine maps' names.
    """
    output_path = _resolve_map_dir(output_dir)
    if not force and _has_complete_maps(output_path, CANINE_SOURCE):
        return output_path
    if output_dir is not None and not _holds_only_maps(output_path, CANINE_SOURCE):
        raise ValidationError(
            f"output_dir {output_path} holds files other than the canine "
            "recombination maps. Publishing the map set there would delete "
            "any other chr*_recomb.tsv file, and a directory holding "
            "unrelated files is not a map directory. Pass a new or empty "
            "directory."
        )
    return download_recombination_maps(CANINE_SOURCE, output_path)


def load_recombination_map(
    chrom: Union[int, str],
    species: str | Species | None = "canine",
    data_dir: Optional[Union[str, Path]] = None,
) -> pd.DataFrame:
    """Load recombination map for a specific chromosome.

    Args:
        chrom: Chromosome number (1-38 for canine, 1-18 for feline) or 'X'.
        species: Species name, alias or record, or None for a caller
            supplying its own maps.
        data_dir: Directory containing caller-supplied maps. None uses the
            managed map directory for a species with a built-in source.

    Returns:
        DataFrame with pos and rate columns and cM when available. A missing
        rate leaves the interval following its position undefined.

    Raises:
        RecombinationMapNotFound: If the map file is missing or the species
            has no built-in map source and no directory was supplied.
        DataDownloadError: If the file cannot be read or lacks pos/rate columns.
        ValidationError: If the species is not one this package knows.
    """
    record = resolve_species(species)
    key = record.key if record else None
    if data_dir is None and key not in RECOMB_SOURCES:
        raise RecombinationMapNotFound(_own_maps_message(key))
    data_path = _resolve_map_dir(data_dir)
    chrom_str = normalize_chrom(chrom)
    if (
        not chrom_str
        or "/" in chrom_str
        or "\\" in chrom_str
        or ".." in chrom_str
        or "\x00" in chrom_str
    ):
        raise ValidationError(
            f"Invalid chromosome {chrom!r}: must not contain path separators or '..'"
        )
    map_file = data_path / f"chr{chrom_str}_recomb.tsv"
    try:
        resolved_data = data_path.resolve()
        resolved_map = map_file.resolve()
    except (OSError, RuntimeError) as e:
        raise DataDownloadError(
            f"Could not resolve recombination map {map_file}: {e}"
        ) from e
    if not resolved_map.is_relative_to(resolved_data):
        raise ValidationError(
            f"Invalid chromosome {chrom!r}: resolved map path escapes data directory"
        )

    if not map_file.exists():
        remedy = (
            f"Run ensure_recomb_maps(species={key!r}) first to download them."
            if key in RECOMB_SOURCES
            else _own_maps_message(key)
        )
        raise RecombinationMapNotFound(
            f"Recombination map not found: {map_file}\n{remedy}"
        )

    try:
        df = pd.read_csv(map_file, sep="\t")
    except (
        OSError,
        UnicodeError,
        pd.errors.ParserError,
        pd.errors.EmptyDataError,
    ) as e:
        raise DataDownloadError(
            f"Could not read recombination map {map_file}: {e}"
        ) from e

    missing = {"pos", "rate"} - set(df.columns)
    if missing:
        raise DataDownloadError(
            f"Recombination map {map_file} is missing required columns: {sorted(missing)}"
        )

    for col in ("pos", "rate", "cM"):
        if col not in df.columns:
            continue
        original = df[col]
        numeric = pd.to_numeric(original, errors="coerce")
        df[col] = numeric.where(np.isfinite(numeric))
        invalid = original[df[col].isna() & original.notna()]
        if not invalid.empty:
            logger.warning(
                f"Recombination map chr{chrom_str}: {len(invalid)} non-numeric "
                f"or non-finite values in '{col}' column treated as missing. "
                f"Sample values: {invalid.head(3).tolist()}"
            )

    return df.dropna(subset=["pos"])


def _own_maps_message(key: str | None) -> str:
    return (
        f"There are no built-in recombination maps for {key!r}; "
        "pass data_dir pointing at your own chr{N}_recomb.tsv files."
    )


def get_recombination_rate_for_region(
    chrom: Union[int, str],
    start: int,
    end: int,
    species: str | Species | None = "canine",
    data_dir: Optional[str] = None,
    genome_build: Optional[str] = None,
    lifter: Optional[CoordinateLifter] = None,
) -> pd.DataFrame:
    """Get recombination rate data for a genomic region, or raise why there is none.

    The one lookup behind the recombination overlay. Every reason there is
    no frame is a ``PyLocusZoomError`` subclass, so a caller that would rather
    draw without the overlay catches that one base class; the plotter does.

    Args:
        chrom: Chromosome number or name.
        start: Start position (bp).
        end: End position (bp).
        species: Species name, alias or record, or None for a caller
            supplying its own maps.
        data_dir: Read-only caller maps, already in the target build. None
            uses the managed maps, downloading them on first use.
        genome_build: Target genome build (e.g., "canfam4"). Managed maps
            use the chain their build registers when conversion is needed.
            Caller maps are already in this build.
        lifter: Lift the loaded maps, managed or caller, through this lifter
            instead. The maps must be in the lifter's source build; the
            registered chain is then not consulted, and ``genome_build``
            only supplies the UCSC chromosome names.

    Returns:
        DataFrame with pos and rate columns for the region, plus the last row
        at or before its start and the first row at or after its end, so the
        interval at each edge can be drawn when its rate is present.

    Raises:
        RecombinationMapNotFound: If the species has no built-in maps and no
            ``data_dir`` was given, or there is no map for the chromosome.
        DataDownloadError: If the managed maps or the liftover chain cannot
            be downloaded, read or written.
        OptionalDependencyMissing: If liftover needs pyliftover and it is
            not installed.
        ValidationError: If the species is unknown, no chain reaches
            ``genome_build``, or the lift maps none of the chromosome's
            positions.

    Note:
        Built-in canine recombination maps are in CanFam3.1 coordinates.
        With no data_dir and genome_build="canfam4", positions are lifted over.
        This requires pyliftover: pip install pyliftover
    """
    record = resolve_species(species)
    map_dir = ensure_recomb_maps(species=record, data_dir=data_dir)
    if map_dir is None:
        raise RecombinationMapNotFound(
            _own_maps_message(record.key if record else None)
        )
    # With no data_dir, ensure_recomb_maps returned a directory only for a
    # species with built-in maps.
    source = (
        RECOMB_SOURCES[record.key]
        if data_dir is None and lifter is None and record is not None
        else None
    )
    target = resolve_build(genome_build)
    lift_build = target
    if (
        source is not None
        and genome_build
        and assembly_token(genome_build) != source.native_build
    ):
        native = GENOME_BUILDS[source.native_build]
        if target is None or native.chain_url(target) is None:
            raise ValidationError(
                f"Built-in {source.species} maps use {source.native_build}; "
                f"no liftover chain is available for {genome_build!r}. "
                "Supply data_dir with maps in the requested build."
            )
        lifter = chain_lifter(native, target)
        lift_build = native
    df = load_recombination_map(chrom, species=record, data_dir=map_dir)
    if lifter is not None:
        logger.debug(f"Lifting over recombination map for chr{chrom}")
        df = _lift_map(df, lifter, chrom, lift_build)

    return map_rows_covering(df, start, end)[["pos", "rate"]].reset_index(drop=True)


def _lift_map(
    df: pd.DataFrame,
    lifter: CoordinateLifter,
    chrom: Union[int, str],
    build: Optional[GenomeBuild],
) -> pd.DataFrame:
    """Lift a recombination map, keeping each rate with the interval it covers.

    A row's ``rate`` covers the interval from its ``pos`` to the next row's. A
    target interval is known only when its two ends were consecutive source
    rows that lifted to the same strand, in source order on the forward strand
    and swapped on the reverse strand; any other row's rate is missing. A
    swapped interval's rate moves to the row that is now on the left. The last
    row starts no interval and keeps the rate it had.

    Args:
        df: One chromosome's map rows with ``pos`` and ``rate`` columns, in any
            order and with any index.
        lifter: Lifter from the map's build to the target build.
        chrom: Chromosome of the map, bare or ``chr``-prefixed.
        build: Build whose UCSC chromosome renames apply, or None for none.

    Returns:
        The rows that lifted, sorted by target ``pos``. Only ``pos`` and
        ``rate`` describe the target build.

    Raises:
        ValidationError: If the map has rows and none of them lift, or a
            source position or lifted target is not a valid base position.
    """
    chrom = normalize_chrom(chrom)
    df = df.sort_values("pos", kind="stable").reset_index(drop=True)
    lift = liftover_region(df, chrom=chrom, lifter=lifter, pos_col="pos", build=build)
    if lift.lifted_df.empty and not df.empty:
        raise ValidationError(
            f"Liftover mapped none of the {len(df)} positions in the "
            f"chr{chrom} recombination map: {describe_drops(lift, chrom)}"
        )
    df = lift.lifted_df.assign(
        reverse=np.array(lift.reverse_strand, dtype=bool)
    ).sort_values("pos", kind="stable")
    # The index still numbers the rows in source order.
    source_row = df.index.to_series()
    step = source_row.shift(-1) - source_row
    forward = ~df["reverse"] & ~df["reverse"].shift(-1, fill_value=False) & step.eq(1)
    reverse = df["reverse"] & df["reverse"].shift(-1, fill_value=False) & step.eq(-1)
    rates = df["rate"]
    df["rate"] = rates.where(forward | step.isna()).mask(reverse, rates.shift(-1))
    return df


def map_rows_covering(df: pd.DataFrame, start: int, end: int) -> pd.DataFrame:
    """Rows of a recombination map whose rate interval meets ``[start, end]``.

    A row's ``rate`` covers the interval from its ``pos`` to the next row's,
    so a region needs the rows inside it, the last row at or before ``start``,
    which holds the rate at the left edge, and the first row at or after
    ``end``, which closes the interval at the right edge.

    Args:
        df: Map rows with a ``pos`` column, in any order.
        start: Left edge of the region (bp).
        end: Right edge of the region (bp).

    Returns:
        The covering rows, sorted by ``pos``.
    """
    df = df.sort_values("pos", kind="stable")
    first = max(int(df["pos"].searchsorted(start, side="right")) - 1, 0)
    last = int(df["pos"].searchsorted(end, side="left")) + 1
    return df.iloc[first:last]


def ensure_recomb_maps(
    species: str | Species | None = "canine",
    data_dir: Optional[str] = None,
) -> Optional[Path]:
    """Ensure recombination maps are available, downloading if needed.

    Args:
        species: Species name, alias or record, or None for a caller
            supplying its own maps.
        data_dir: Read-only caller directory. Only None selects the managed cache
            and permits downloads.

    Returns:
        Path to the recombination maps directory, or None if the species has
        no built-in map set and no caller directory was supplied.

    Raises:
        ValidationError: If the species is not one this package knows.
        DataDownloadError: If the species has maps and they could not be
            fetched or written.
    """
    record = resolve_species(species)
    if data_dir is not None:
        return Path(data_dir)
    source = RECOMB_SOURCES.get(record.key) if record else None
    if source is None:
        logger.debug(f"No built-in recombination maps for species: {species}")
        return None

    output_path = get_default_data_dir()

    if _has_complete_maps(output_path, source):
        logger.debug(f"Recombination maps already exist at {output_path}")
        return output_path

    return download_recombination_maps(source, output_path)
