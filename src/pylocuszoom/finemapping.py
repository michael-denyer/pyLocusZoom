"""Fine-mapping/SuSiE data handling for pyLocusZoom.

Provides utilities for loading, validating, and preparing statistical
fine-mapping results (SuSiE, FINEMAP, etc.) for visualization.
"""

from numbers import Complex, Real
from typing import List, Optional

import pandas as pd

from .exceptions import FinemappingValidationError, ValidationError
from .logging import logger
from .schemas import Canonical, finemapping_plot_spec
from .utils import filter_by_region, whole_region
from .validation import check

_CS_ID_MIN = -(2**63)
_CS_ID_STOP = 2**63


def filter_finemapping_by_region(
    df: pd.DataFrame,
    chrom: int | str,
    start: int,
    end: int,
    pos_col: str = Canonical.POS,
    chrom_col: Optional[str] = Canonical.CHROM,
) -> pd.DataFrame:
    """Filter fine-mapping data to a genomic region.

    Args:
        df: Fine-mapping DataFrame.
        chrom: Chromosome number or name.
        start: Start position.
        end: End position.
        pos_col: Column name for position.
        chrom_col: Column name for chromosome, or None to filter by position
            only.

    Returns:
        Filtered DataFrame containing only variants in the region.
    """
    filtered = filter_by_region(
        df,
        region=(chrom, start, end),
        chrom_col=chrom_col,
        pos_col=pos_col,
    )
    logger.debug(
        f"Filtered fine-mapping data to {len(filtered)} variants in region "
        f"chr{chrom}:{start}-{end}"
    )
    return filtered


def get_credible_sets(
    df: pd.DataFrame,
    cs_col: str = "cs",
) -> List[int]:
    """Get list of unique credible set IDs.

    Args:
        df: Fine-mapping DataFrame.
        cs_col: Column containing credible set assignments.

    Returns:
        Sorted list of unique credible set IDs (excluding 0/NA).

    Raises:
        FinemappingValidationError: If an assignment is not a whole number.
    """
    if cs_col not in df.columns:
        return []
    return _assigned_credible_sets(_normalize_credible_set_ids(df[cs_col]))


def _assigned_credible_sets(values: pd.Series) -> list[int]:
    """List the distinct assigned IDs in a normalized membership column."""
    return sorted(int(cs_id) for cs_id in values.dropna().unique() if cs_id != 0)


def _normalize_credible_set_ids(
    values: pd.Series,
    error_class: type[ValidationError] = FinemappingValidationError,
) -> pd.Series:
    """Convert whole-number assignments to integers while preserving missing IDs."""
    try:
        kind = values.dtype.kind
        if kind in "fu":
            # Nullable floats truncate fractions and unsigned integers can wrap
            # on cast. Validate the values while they still have their input dtype.
            if (values.lt(_CS_ID_MIN) | values.ge(_CS_ID_STOP)).any():
                raise ValidationError(
                    "credible-set ID is outside the signed int64 range"
                )
            if kind == "f" and values.dropna().mod(1).ne(0).any():
                raise ValidationError("credible-set ID has a fractional part")
        if kind in "bifu":
            return values.astype("Int64")
        return pd.Series(
            [_parse_credible_set_id(value) for value in values],
            dtype="Int64",
            index=values.index,
            name=values.name,
        )
    except (TypeError, ValueError, OverflowError) as e:
        raise error_class(
            f"Credible set column '{values.name}' must contain signed 64-bit integers "
            "or missing values"
        ) from e


def _parse_credible_set_id(value) -> int | None:
    """Parse mixed and string columns without using floating-point coercion."""
    if pd.isna(value):
        return None
    if isinstance(value, Complex) and not isinstance(value, Real):
        raise ValidationError("credible-set ID is complex")
    number = int(value)
    if not _CS_ID_MIN <= number < _CS_ID_STOP:
        raise ValidationError("credible-set ID is outside the signed int64 range")
    if not isinstance(value, (str, bytes)) and value != number:
        raise ValidationError("credible-set ID has a fractional part")
    return number


def filter_by_credible_set(
    df: pd.DataFrame,
    cs_id: int,
    cs_col: str = "cs",
) -> pd.DataFrame:
    """Filter to variants in a specific credible set.

    Args:
        df: Fine-mapping DataFrame.
        cs_id: Credible set ID to filter for.
        cs_col: Column containing credible set assignments.

    Returns:
        Filtered DataFrame containing only variants in the credible set.
    """
    if cs_col not in df.columns:
        raise FinemappingValidationError(
            f"Cannot filter by credible set: column '{cs_col}' not found. "
            f"Available columns: {list(df.columns)}"
        )
    assignments = _normalize_credible_set_ids(df[cs_col])
    return df[assignments == cs_id].copy()


def prepare_finemapping_for_plotting(
    df: pd.DataFrame,
    pos_col: str = Canonical.POS,
    pip_col: str = "pip",
    chrom: Optional[int | str] = None,
    start: Optional[int] = None,
    end: Optional[int] = None,
    chrom_col: Optional[str] = Canonical.CHROM,
) -> pd.DataFrame:
    """Prepare fine-mapping data for plotting.

    Validates, filters, and sorts data for plotting as a line or scatter.

    Args:
        df: Raw fine-mapping DataFrame.
        pos_col: Column name for position.
        pip_col: Column name for PIP.
        chrom: Chromosome of the region to keep. Give chrom, start and end
            together, or none of them to keep every row.
        start: Start position of the region.
        end: End position of the region.
        chrom_col: Chromosome column for region filtering, or None to filter
            by position only.

    Returns:
        Prepared DataFrame sorted by position.

    Raises:
        ValidationError: If only some of chrom, start and end are given, or
            the frame fails the fine-mapping contract.
    """
    check(df, finemapping_plot_spec(pos_col, pip_col))

    result = df.copy()

    # Filter by region if specified
    region = whole_region(chrom, start, end)
    if region is not None:
        result = filter_finemapping_by_region(
            result, *region, pos_col=pos_col, chrom_col=chrom_col
        )

    # Sort by position for line plotting
    result = result.sort_values(pos_col)

    return result


def get_top_pip_variants(
    df: pd.DataFrame,
    n: int = 5,
    pip_col: str = "pip",
    pip_threshold: float = 0.0,
) -> pd.DataFrame:
    """Get top variants by posterior inclusion probability.

    Args:
        df: Fine-mapping DataFrame.
        n: Number of top variants to return.
        pip_col: Column containing PIP values.
        pip_threshold: Minimum PIP threshold.

    Returns:
        DataFrame with top N variants by PIP.
    """
    filtered = df[df[pip_col] >= pip_threshold]
    return filtered.nlargest(n, pip_col)
