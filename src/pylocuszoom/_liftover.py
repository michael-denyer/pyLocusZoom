"""Coordinate-liftover port and the pure liftover transforms.

The liftover math is a pure per-position loop; its only external dependency is
a ``CoordinateLifter``, which is pyliftover's ``convert_coordinate`` contract.
``pyliftover.LiftOver`` satisfies it directly; tests use ``InMemoryLifter``, so
the coordinate math is exercised without a chain file or network access.

pyliftover positions are 0-based on both sides. Every position column in this
package is 1-based, so each query subtracts one and each hit adds it back.
"""

import gzip
import hashlib
import io
import os
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from enum import Enum
from functools import lru_cache
from numbers import Real
from pathlib import Path
from typing import (
    BinaryIO,
    List,
    NamedTuple,
    Optional,
    Protocol,
    Tuple,
    Union,
    cast,
    runtime_checkable,
)

import pandas as pd

from ._data import absolute_positions
from ._http import staged_path, stream_file
from .exceptions import DataDownloadError, OptionalDependencyMissing, ValidationError
from .genome_build import GenomeBuild, resolve_build, ucsc_chrom
from .logging import logger
from .schemas import Canonical
from .utils import _platform_cache_base
from .validation import resolve_column


@runtime_checkable
class CoordinateLifter(Protocol):
    """Maps a genomic coordinate to lifted coordinates in another build.

    This is pyliftover's ``LiftOver.convert_coordinate``, so a ``LiftOver``
    instance is a lifter as it stands.
    """

    def convert_coordinate(self, chrom: str, pos: int, /) -> Optional[List[Tuple]]:
        """Return ``[(chrom, pos, strand, score), ...]`` for a 0-based position.

        ``[]`` when the position does not lift; None when the chain does not
        know the chromosome at all.
        """
        ...


class InMemoryLifter:
    """Test adapter serving lifted coordinates from a dict.

    Keys are ``(chain chromosome, 0-based position)``. A value is a 0-based
    target position on the same chromosome, a ``(chrom, pos)`` tuple for a hit
    on another chromosome, or a list of positions for an ambiguous multi-mapping.
    A chromosome with no key returns None, as pyliftover does.
    """

    def __init__(self, mapping: dict) -> None:
        self._mapping = mapping
        self._chroms = {chrom for chrom, _ in mapping}

    def convert_coordinate(self, chrom: str, pos: int, /) -> Optional[List[Tuple]]:
        if chrom not in self._chroms:
            return None
        target = self._mapping.get((chrom, pos))
        if target is None:
            return []
        if isinstance(target, list):
            return [(chrom, p, "+", 0) for p in target]
        if isinstance(target, tuple):
            return [(target[0], target[1], "+", 0)]
        return [(chrom, target, "+", 0)]


@lru_cache(maxsize=4)
def load_chain(
    chain_path: Union[str, os.PathLike], *, sha256: Optional[str] = None
) -> CoordinateLifter:
    """Load a UCSC chain file as a pyliftover lifter, once per path.

    The only way a named chain file becomes a lifter, whether the caller named
    it or it is the package's cached download.

    Args:
        chain_path: Chain file, plain or gzipped.
        sha256: Optional expected SHA-256 hex digest verified on the exact
            bytes before parsing.

    Raises:
        OptionalDependencyMissing: If pyliftover is not installed.
        ValidationError: If the chain is missing, fails SHA-256 verification,
            is unreadable, or has no mappings.
    """
    path = Path(chain_path)
    return _parse_chain(path, gzipped=path.suffix == ".gz", sha256=sha256)


def _parse_chain(
    path: Path,
    *,
    gzipped: bool,
    source: Optional[str] = None,
    sha256: Optional[str] = None,
) -> CoordinateLifter:
    """Parse one chain file, gzipped or plain whatever its name says.

    A download is parsed under a ``.part`` name before it is published, so the
    file's own suffix cannot choose the opener, and errors name ``source``
    (the URL) in place of a file that is about to be removed. When ``sha256``
    is provided, the file bytes are hashed and verified before those same bytes
    are parsed, preventing TOCTOU or stale-cache substitution.
    """
    name = source or path
    try:
        from pyliftover import LiftOver
    except ImportError as e:
        raise OptionalDependencyMissing(
            "pyliftover is required for liftover. Install it with: pip install pyliftover"
        ) from e

    logger.info(f"Loading liftover chain {path}")
    try:
        # pyliftover raises bare Exception for malformed headers and blocks.
        # Translate at this adapter, and close the stream even when parsing fails.
        with open(path, "rb") as raw_stream:
            if sha256 is not None:
                raw_bytes = raw_stream.read()
                digest = hashlib.sha256(raw_bytes).hexdigest()
                if digest != sha256.lower():
                    raise ValidationError(
                        f"Liftover chain {name} failed SHA-256 verification"
                    )
                source_stream: BinaryIO = io.BytesIO(raw_bytes)
            else:
                source_stream = raw_stream
            if gzipped:
                with gzip.GzipFile(fileobj=source_stream, mode="rb") as stream:
                    lifter = LiftOver(stream)
            else:
                lifter = LiftOver(source_stream)
    except ValidationError:
        raise
    except Exception as e:
        raise ValidationError(f"Liftover chain {name} is unreadable: {e}") from e
    if not lifter.chain_file.chains:
        raise ValidationError(f"Liftover chain {name} contains no mappings")
    return lifter


def chain_lifter(source: GenomeBuild, target: GenomeBuild) -> CoordinateLifter:
    """Return the lifter for a registered chain, downloading it on first use.

    Chains are cached under the platform cache's ``liftover`` leaf, beside the
    recombination maps rather than inside them. A download reaches the cache
    only if it parses, so it never replaces a cached chain with content that
    is not one. A cached chain that does not parse is replaced by the next
    download that does, and is otherwise left alone, because removing it could
    remove a chain another process has just published. Once a process has a
    lifter it keeps it, whatever happens to the cached file.

    Args:
        source: Build the coordinates are in.
        target: Build to lift them to.

    Raises:
        ValidationError: If no chain from ``source`` to ``target`` is registered.
        DataDownloadError: If the chain cannot be downloaded, or the download
            is unreadable.
        OptionalDependencyMissing: If pyliftover is not installed.
    """
    url = source.chain_url(target)
    if url is None:
        raise ValidationError(
            f"No liftover chain is registered from {source.assembly_name} "
            f"to {target.assembly_name}"
        )
    filename = url.rsplit("/", 1)[-1]
    if (
        not filename
        or filename in (".", "..")
        or "/" in filename
        or "\\" in filename
        or "\x00" in filename
    ):
        raise ValidationError(f"Invalid liftover chain filename derived from {url!r}")
    cache_dir = _platform_cache_base() / "liftover"
    try:
        resolved_cache = cache_dir.resolve()
        path = (resolved_cache / filename).resolve()
    except (OSError, RuntimeError) as e:
        raise DataDownloadError(
            f"Could not write liftover chain {cache_dir / filename}: {e}"
        ) from e
    if path == resolved_cache or not path.is_relative_to(resolved_cache):
        raise ValidationError(
            f"Invalid liftover chain filename derived from {url!r}: "
            "resolved path escapes liftover cache directory"
        )
    return _cached_chain(url, path, source.chain_sha256(target))


@lru_cache(maxsize=4)
def _cached_chain(
    url: str, path: Path, sha256: Optional[str] = None
) -> CoordinateLifter:
    """Load the chain cached at ``path``, downloading it if invalid or unparseable."""
    try:
        return load_chain(path, sha256=sha256)
    except ValidationError as e:
        if path.exists():
            logger.warning(f"Liftover chain {path} is unusable ({e}); refetching")
    return _download_chain(url, path, sha256=sha256)


def _download_chain(
    url: str, path: Path, *, sha256: Optional[str] = None
) -> CoordinateLifter:
    """Download one chain and publish it to the cache only if it parses."""
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        logger.info(f"Downloading liftover chain {url}")
        with staged_path(path) as partial:
            stream_file(url, partial, desc="Liftover chain", sha256=sha256)
            lifter = _parse_chain(partial, gzipped=path.suffix == ".gz", source=url)
    except OSError as e:
        raise DataDownloadError(f"Could not write liftover chain {path}: {e}") from e
    except ValidationError as e:
        raise DataDownloadError(str(e)) from e
    return lifter


class _Outcome(Enum):
    LIFTED = "lifted"
    UNMAPPED = "unmapped"
    MULTI_MAPPED = "multi_mapped"
    CROSS_CHROM = "cross_chrom"


def _lift_one(
    lifter: CoordinateLifter, chrom: str, pos: int
) -> Tuple[_Outcome, Optional[int], Optional[str]]:
    """Lift one 1-based position, keeping only a single same-chromosome hit."""
    hits = lifter.convert_coordinate(chrom, pos - 1)
    if not hits:
        return _Outcome.UNMAPPED, None, None
    if len(hits) > 1:
        return _Outcome.MULTI_MAPPED, None, None
    if hits[0][0] != chrom:
        return _Outcome.CROSS_CHROM, None, None
    target = hits[0][1]
    if (
        isinstance(target, bool)
        or not isinstance(target, Real)
        or not 0 <= target < 2**63 - 1
        or target % 1
    ):
        raise ValidationError(
            f"Invalid zero-based liftover target {target!r} for {chrom}:{pos}"
        )
    return _Outcome.LIFTED, int(target) + 1, hits[0][2]


@dataclass(frozen=True, eq=False)
class RegionLiftResult:
    """Outcome of lifting one region's SNP positions to another genome build.

    Attributes:
        lifted_df: The input rows that lifted, in input order, with the
            position column replaced by the target-build position. Every other
            column, p-values and LD included, travels with its row unchanged.
        lead_pos: Lifted lead position, or None when no lead was asked for or
            it did not lift cleanly.
        source_lead_pos: The lead position the caller asked to lift.
        start: Smallest lifted position, or None when nothing lifted.
        end: Largest lifted position, or None when nothing lifted.
        n_unmapped: Rows the chain has no target for.
        n_multimapped: Rows with more than one target locus.
        n_cross_chrom: Rows whose only target is on another chromosome.
        is_collinear: False when the lifted SNPs change order between builds,
            meaning the region is locally rearranged and a left-to-right plot
            misrepresents it.
        reverse_strand: Whether each retained row mapped to the reverse strand, in row order.
        chain_has_chrom: False when the chain does not know the region's
            chromosome at all, so nothing could lift; usually a naming
            mismatch between the frame and the chain.
    """

    lifted_df: pd.DataFrame
    lead_pos: Optional[int]
    source_lead_pos: Optional[int]
    start: Optional[int]
    end: Optional[int]
    n_unmapped: int
    n_multimapped: int
    n_cross_chrom: int
    is_collinear: bool
    chain_has_chrom: bool = True
    reverse_strand: tuple[bool, ...] = ()

    @property
    def n_lifted(self) -> int:
        """Rows that lifted to exactly one locus on the same chromosome."""
        return len(self.lifted_df)

    @property
    def n_dropped(self) -> int:
        """Rows dropped for any reason."""
        return self.n_unmapped + self.n_multimapped + self.n_cross_chrom

    @property
    def n_input(self) -> int:
        """Rows the caller asked to lift."""
        return self.n_lifted + self.n_dropped


def liftover_region(
    region_df: pd.DataFrame,
    *,
    chrom: Union[int, str],
    lifter: CoordinateLifter,
    pos_col: str = Canonical.POS,
    lead_pos: Optional[int] = None,
    build: Union[str, GenomeBuild, None] = None,
) -> RegionLiftResult:
    """Lift one region's SNP positions to another genome build.

    A SNP is kept only when it lifts to exactly one locus on the same
    chromosome; unmapped, multi-mapped and cross-chromosome SNPs are dropped
    and counted by reason. Only positions change.

    Args:
        region_df: GWAS rows for one chromosome, in the source build.
        chrom: Chromosome of the region, bare or ``chr``-prefixed. The chain
            is queried with the UCSC name, so ``build``'s renames apply.
        lifter: Coordinate lifter exposing ``convert_coordinate``, such as
            ``pyliftover.LiftOver``.
        pos_col: 1-based position column to lift.
        lead_pos: 1-based lead-SNP position to lift alongside the region.
        build: Build whose UCSC chromosome renames apply, such as canine
            PLINK code 39 queried as ``chrX``; a name or a record. None, or a
            build the package does not know, applies none.

    Returns:
        RegionLiftResult with the lifted rows and the drop counts.

    Raises:
        ValidationError: If the position column is missing or ambiguous, or
            a source or target coordinate is not a valid whole base position.

    Example:
        >>> from pyliftover import LiftOver
        >>> lift = liftover_region(
        ...     region_df, chrom=12, lifter=LiftOver("canFam3ToCanFam4.over.chain.gz")
        ... )
        >>> lift.n_lifted, lift.n_dropped
    """
    resolve_column(region_df, pos_col, parameter="pos_col")
    positions = absolute_positions(region_df[pos_col], pos_col)
    if lead_pos is not None:
        lead_pos = int(
            absolute_positions(pd.Series([lead_pos], dtype=object), "lead_pos").iat[0]
        )
    name = ucsc_chrom(chrom, resolve_build(build))
    outcomes = [_lift_one(lifter, name, pos) for pos in positions]
    keep = [outcome is _Outcome.LIFTED for outcome, _, _ in outcomes]
    lifted = region_df.loc[keep].copy()
    lifted[pos_col] = pd.Series(
        [new_pos for _, new_pos, _ in outcomes if new_pos is not None],
        index=lifted.index,
        dtype="int64",
    )

    counts = Counter(outcome for outcome, _, _ in outcomes)

    old_kept = positions.loc[keep].to_numpy()
    new_kept = lifted[pos_col].to_numpy()
    in_old_order = new_kept[old_kept.argsort(kind="stable")]
    is_collinear = bool((in_old_order[1:] >= in_old_order[:-1]).all())

    return RegionLiftResult(
        lifted_df=lifted,
        lead_pos=(
            _lift_one(lifter, name, lead_pos)[1] if lead_pos is not None else None
        ),
        source_lead_pos=lead_pos,
        start=int(new_kept.min()) if len(new_kept) else None,
        end=int(new_kept.max()) if len(new_kept) else None,
        n_unmapped=counts[_Outcome.UNMAPPED],
        n_multimapped=counts[_Outcome.MULTI_MAPPED],
        n_cross_chrom=counts[_Outcome.CROSS_CHROM],
        is_collinear=is_collinear,
        reverse_strand=tuple(
            strand == "-" for _, pos, strand in outcomes if pos is not None
        ),
        chain_has_chrom=lifter.convert_coordinate(name, 0) is not None,
    )


def describe_drops(result: RegionLiftResult, chrom: Union[int, str]) -> str:
    """Say why rows did not lift, naming a chromosome the chain lacks."""
    if not result.chain_has_chrom:
        return (
            f"chr{chrom} is unknown to the liftover chain; check chromosome "
            "naming against the chain"
        )
    return (
        f"{result.n_unmapped} unmapped, {result.n_multimapped} multi-mapped, "
        f"{result.n_cross_chrom} on another chromosome"
    )


def _build_name(build: Union[str, GenomeBuild, None]) -> str:
    """Name a target build in a message, by its assembly where it is known."""
    target = resolve_build(build)
    return target.assembly_name if target else str(build or "the target build")


class LeadDrop(Enum):
    """Why a requested lead cannot be used in the target build."""

    UNLIFTED = "did not lift to {build}"
    ON_ANOTHER_SNP = (
        "is not a SNP of the data and lifted onto another SNP's position in {build}"
    )
    OUTSIDE_WINDOW = "lifted outside the window of the region's SNPs in {build}"

    def describe(
        self,
        chrom: Union[int, str],
        lead_pos: int,
        build: Union[str, GenomeBuild, None],
    ) -> str:
        """Say what happened to the source-build lead, without what follows from it."""
        return (
            f"Lead SNP at chr{chrom}:{lead_pos} "
            f"{self.value.format(build=_build_name(build))}"
        )


@dataclass(frozen=True, eq=False)
class LiftedPanel:
    """One panel's lift and the surviving rows at its requested source lead.

    An empty index means the requested position had no matching rows. None
    permits automatic lead selection, including after an unusable lead drops.
    """

    result: RegionLiftResult
    source_lead_rows: Optional[pd.Index]
    drop: Optional[LeadDrop]

    @classmethod
    def in_window(
        cls,
        result: RegionLiftResult,
        source_pos: pd.Series,
        start: int,
        end: int,
    ) -> "LiftedPanel":
        """Decide the lead's fate only after all panels have set the bounds."""
        requested, target = result.source_lead_pos, result.lead_pos
        if requested is None:
            return cls(result, None, None)
        if target is None:
            return cls(result, None, LeadDrop.UNLIFTED)
        rows = source_pos.index[source_pos.eq(requested)]
        if rows.empty and result.lifted_df[Canonical.POS].eq(target).any():
            return cls(result, None, LeadDrop.ON_ANOTHER_SNP)
        if not start <= target <= end:
            return cls(result, None, LeadDrop.OUTSIDE_WINDOW)
        return cls(result, rows, None)


@dataclass(frozen=True)
class LiftedWindow:
    """One shared target window with a result for each panel, in input order.

    Attributes:
        start: Window start in the target build, keeping each panel's source
            margin before its first lifted SNP, across all panels.
        end: Window end in the target build, keeping each panel's source
            margin after its last lifted SNP, across all panels.
        panels: Each panel's lift and lead outcome, in input order.
        notes: Sentences the caller should pass on to the user, such as a
            region rearranged between builds.
    """

    start: int
    end: int
    panels: tuple[LiftedPanel, ...]
    notes: tuple[str, ...]


class PanelLiftInput(NamedTuple):
    """One panel's selected frame and the source-build lead to lift with it."""

    frame: pd.DataFrame
    lead_pos: Optional[int]


def lift_window(
    panels: Iterable[PanelLiftInput],
    *,
    chrom: Union[int, str],
    start: int,
    end: int,
    lifter: CoordinateLifter,
    build: Union[str, GenomeBuild, None],
) -> LiftedWindow:
    """Lift selected regional frames and their leads, keeping source margins.

    Frames have canonical positions and unique local row keys. The requested
    bounds need not lift themselves. Preserve each panel's margins around its
    surviving SNPs and take the union for the figure.

    Args:
        panels: One ``(frame, lead_pos)`` pair per panel, in source-build
            coordinates; ``lead_pos`` is None for no requested lead.
        chrom: Chromosome of the region.
        start: Source-build region start.
        end: Source-build region end.
        lifter: Lifter from the source build to the target build.
        build: Target build, used for its chromosome renames and in messages.

    Returns:
        The shared target window and one lift per panel.

    Raises:
        ValidationError: If no SNP of a panel's region lifts.
    """
    where = f"chr{chrom}:{start}-{end}"
    lifted = []
    bounds = None
    for frame, lead_pos in panels:
        result = liftover_region(
            frame, chrom=chrom, lifter=lifter, lead_pos=lead_pos, build=build
        )
        if result.lifted_df.empty:
            raise ValidationError(
                f"No SNP in {where} lifted to {_build_name(build)}: "
                f"{describe_drops(result, chrom)}"
            )
        if result.n_dropped:
            logger.info(
                "Liftover dropped {}/{} SNPs in {} ({})",
                result.n_dropped,
                result.n_input,
                where,
                describe_drops(result, chrom),
            )
        source_pos = frame.loc[result.lifted_df.index, Canonical.POS]
        # A non-empty lift always has bounds.
        lifted_start, lifted_end = cast(int, result.start), cast(int, result.end)
        left = max(1, lifted_start - (int(source_pos.min()) - start))
        right = max(lifted_end + (end - int(source_pos.max())), left + 1)
        if bounds is not None:
            left, right = min(bounds[0], left), max(bounds[1], right)
        bounds = left, right
        lifted.append((result, source_pos))

    if bounds is None:
        raise ValidationError("At least one regional panel is required for liftover")
    notes = ()
    if any(not result.is_collinear for result, _ in lifted):
        notes = (
            f"{where} is rearranged between builds; the regional plot's "
            "left-to-right order may misrepresent it",
        )
    return LiftedWindow(
        start=bounds[0],
        end=bounds[1],
        panels=tuple(
            LiftedPanel.in_window(result, pos, *bounds) for result, pos in lifted
        ),
        notes=notes,
    )
