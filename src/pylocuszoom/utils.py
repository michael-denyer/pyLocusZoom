"""Utility functions for pyLocusZoom.

Shared helpers used across multiple modules.

"""

import os
import re
import sys
import warnings
from pathlib import Path
from typing import TYPE_CHECKING, Any, Optional, Union

import pandas as pd

from ._data import absolute_positions
from .exceptions import ValidationError
from .schemas import Canonical
from .validation import resolve_column

if TYPE_CHECKING:
    from pyspark.sql import DataFrame as SparkDataFrame

# Type alias for DataFrames (pandas or PySpark)
DataFrameLike = Union[pd.DataFrame, "SparkDataFrame"]


def _unused_column_name(columns: pd.Index, preferred: str) -> str:
    """Pick a name for a derived column without replacing an input column."""
    name = preferred
    while name in columns:
        name += "_"
    return name


def _platform_cache_base() -> Path:
    """Return the platform-appropriate pyLocusZoom cache root.

    Single source of truth for cache placement. Recombination maps and Ensembl
    annotations both live under this root; each appends its own leaf
    (``recombination_maps`` / ``ensembl``).

    Resolution order:
    - Explicit override: ``$PYLOCUSZOOM_CACHE_DIR`` (recommended on multi-tenant
      Databricks clusters to isolate cache storage from shared DBFS paths)
    - Windows: %LOCALAPPDATA%/pylocuszoom (or ~/AppData/Local/pylocuszoom if unset)
    - Databricks (``/dbfs`` present): /dbfs/FileStore/reference_data
    - macOS/Linux: $XDG_CACHE_HOME/pylocuszoom (or ~/.cache/pylocuszoom)
    """
    override = os.environ.get("PYLOCUSZOOM_CACHE_DIR")
    if override:
        return Path(override).expanduser()

    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local"))
    elif os.path.exists("/dbfs"):
        return Path("/dbfs/FileStore/reference_data")
    else:
        xdg_cache = os.environ.get("XDG_CACHE_HOME")
        base = Path(xdg_cache) if xdg_cache else Path.home() / ".cache"

    return base / "pylocuszoom"


def is_spark_dataframe(df: Any) -> bool:
    """Check if object is a PySpark DataFrame.

    Args:
        df: Object to check.

    Returns:
        True if PySpark DataFrame, False otherwise.
    """
    # Check class name to avoid importing pyspark
    return type(df).__name__ == "DataFrame" and type(df).__module__.startswith(
        "pyspark"
    )


def to_pandas(
    df: DataFrameLike,
    sample_size: Optional[int] = None,
) -> pd.DataFrame:
    """Convert DataFrame-like object to pandas DataFrame.

    Every public plot method calls this on the frames it is given, so the
    library's own boundary is the only place a Spark frame is collected.

    Supports pandas DataFrames (returned as-is) and PySpark DataFrames
    (converted to pandas). For large PySpark DataFrames, use sample_size
    to limit the data transferred.

    Args:
        df: pandas DataFrame or PySpark DataFrame.
        sample_size: For PySpark, limit to this many rows. If None,
            converts entire DataFrame (may be slow for large data).

    Returns:
        pandas DataFrame.

    Raises:
        ValidationError: If df is not a supported DataFrame type.

    Example:
        >>> # PySpark DataFrame
        >>> pdf = to_pandas(spark_df, sample_size=100000)
        >>>
        >>> # pandas DataFrame (passthrough)
        >>> pdf = to_pandas(pandas_df)
    """
    if isinstance(df, pd.DataFrame):
        return df

    if is_spark_dataframe(df) and sample_size is not None:
        # Sample to limit data transfer
        total = df.count()
        if total > sample_size:
            fraction = sample_size / total
            df = df.sample(fraction=fraction, seed=42)

    # toPandas() is the Spark contract, and the only one this function needs:
    # Databricks Connect and other wrappers satisfy it without being importable
    # as pyspark, so is_spark_dataframe alone would turn them away.
    if hasattr(df, "toPandas"):
        return df.toPandas()

    raise ValidationError(
        f"Unsupported DataFrame type: {type(df).__name__}. "
        f"Expected pandas.DataFrame or pyspark.sql.DataFrame"
    )


# A leading "chr" in any case; one later in the name (chrUn_chr5) is kept.
_CHR_PREFIX = re.compile(r"^chr", re.IGNORECASE)


def normalize_chrom(chrom: Union[int, str]) -> str:
    """Normalize chromosome identifier by removing a leading 'chr', in any case.

    Args:
        chrom: Chromosome as integer (1, 2, ...) or string ("chr1", "1").

    Returns:
        String without 'chr' prefix (e.g., "1", "X").

    Example:
        >>> normalize_chrom(1)
        '1'
        >>> normalize_chrom("chr1")
        '1'
        >>> normalize_chrom("chrX")
        'X'
        >>> normalize_chrom("Chr1")
        '1'
    """
    return _CHR_PREFIX.sub("", str(chrom))


def normalize_chrom_series(chroms: pd.Series) -> pd.Series:
    """Normalize a column of chromosome identifiers by removing a 'chr' prefix.

    The frame-level companion to :func:`normalize_chrom`, so a column of mixed
    integer and ``"chr1"`` spellings compares equal to a normalized scalar.

    Args:
        chroms: Column of chromosome identifiers, of any dtype.

    Returns:
        A string Series without 'chr' prefixes.

    Example:
        >>> normalize_chrom_series(pd.Series([1, "chr2", "chrX"])).tolist()
        ['1', '2', 'X']
        >>> normalize_chrom_series(pd.Series([1.0, 2.0])).tolist()
        ['1', '2']
    """
    text = chroms.astype(str)
    if pd.api.types.is_float_dtype(chroms):
        # pandas reads an integer column holding a NaN as float; 1.0 means "1".
        integral = chroms.notna() & (chroms % 1 == 0)
        as_int = chroms.where(integral, 0).astype("int64").astype(str)
        text = text.mask(integral, as_int)
    return text.str.replace(_CHR_PREFIX, "", regex=True)


def whole_region(
    chrom: Optional[Union[int, str]], start: Optional[int], end: Optional[int]
) -> Optional[tuple[Union[int, str], int, int]]:
    """Return the region as one tuple, or None when no part of it is given.

    Raises:
        ValidationError: If only some of chrom, start and end are given.
    """
    if chrom is None and start is None and end is None:
        return None
    if chrom is None or start is None or end is None:
        raise ValidationError(
            "A region needs chrom, start and end together, got "
            f"chrom={chrom!r}, start={start!r}, end={end!r}"
        )
    return chrom, start, end


def filter_by_region(
    df: pd.DataFrame,
    region: tuple,
    chrom_col: str | None = Canonical.CHROM,
    pos_col: str = Canonical.POS,
) -> pd.DataFrame:
    """Filter DataFrame to genomic region with inclusive bounds.

    Filters rows where position is within [start, end] (inclusive) and the
    chromosome matches, compared through :func:`normalize_chrom_series`.

    Args:
        df: DataFrame to filter.
        region: Tuple of (chrom, start, end) defining the region.
        chrom_col: Column name for chromosome (default: "chr"). None selects
            by position only, for a frame already scoped to one chromosome.
        pos_col: Column name for position (default: "pos").

    Returns:
        Filtered DataFrame (copy, not view).

    Raises:
        ValidationError: If pos_col, or chrom_col when not None, is not found
            in DataFrame.

    Example:
        >>> filtered = filter_by_region(df, region=(1, 1000000, 2000000))
        >>> filtered = filter_by_region(df, region=("chr1", 1e6, 2e6), pos_col="position")
    """
    chrom, start, end = region

    if resolve_column(df, pos_col, parameter="pos_col") is None:
        raise ValidationError("pos_col must name a position column")
    positions = absolute_positions(df[pos_col], pos_col, allow_strings=False)
    mask = positions.between(start, end)

    if chrom_col is not None:
        resolve_column(
            df,
            chrom_col,
            parameter="chrom_col",
            missing_hint="Pass chrom_col=None to select by position only.",
        )
        mask = mask & (normalize_chrom_series(df[chrom_col]) == normalize_chrom(chrom))

    selected = df[mask].copy()
    selected[pos_col] = positions[mask]
    return selected


def warn_user(message: str) -> None:
    """Emit a ``UserWarning`` pointing at the line that called into the package.

    That is the frame above the outermost package frame, however many package
    or library frames lie in between.
    """
    level = depth = 1
    frame = sys._getframe()
    while frame is not None:
        depth += 1
        if frame.f_globals.get("__name__", "").partition(".")[0] == __package__:
            level = depth
        frame = frame.f_back
    warnings.warn(message, UserWarning, stacklevel=level)
