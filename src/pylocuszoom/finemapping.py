"""Fine-mapping/SuSiE data handling for pyLocusZoom.

Provides utilities for loading, validating, and preparing statistical
fine-mapping results (SuSiE, FINEMAP, etc.) for visualization.
"""

from typing import List, Optional

import pandas as pd

from .exceptions import FinemappingValidationError, ValidationError
from .logging import logger
from .schemas import Canonical, finemapping_plot_spec
from .utils import filter_by_region
from .validation import check


def filter_finemapping_by_region(
    df: pd.DataFrame,
    chrom: int,
    start: int,
    end: int,
    pos_col: str = Canonical.POS,
    chrom_col: Optional[str] = Canonical.CHROM,
) -> pd.DataFrame:
    """Filter fine-mapping data to a genomic region.

    Args:
        df: Fine-mapping DataFrame.
        chrom: Chromosome number.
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
    # Filter out variants not in a credible set (typically cs=0 or NA)
    cs_values = _normalize_credible_set_ids(df[cs_col]).dropna()
    cs_values = cs_values[cs_values != 0]
    return sorted(int(cs_id) for cs_id in cs_values.unique())


def _normalize_credible_set_ids(
    values: pd.Series,
    error_class: type[ValidationError] = FinemappingValidationError,
) -> pd.Series:
    """Convert whole-number assignments to integers while preserving missing IDs."""
    try:
        return values.astype("Int64")
    except (TypeError, ValueError, OverflowError) as e:
        raise error_class(
            f"Credible set column '{values.name}' must contain integers or missing values"
        ) from e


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
    chrom: Optional[int] = None,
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
        chrom: Optional chromosome for region filtering.
        start: Optional start position for region filtering.
        end: Optional end position for region filtering.
        chrom_col: Chromosome column for region filtering, or None to filter
            by position only.

    Returns:
        Prepared DataFrame sorted by position.
    """
    check(df, finemapping_plot_spec(pos_col, pip_col))

    result = df.copy()

    # Filter by region if specified
    if chrom is not None and start is not None and end is not None:
        result = filter_finemapping_by_region(
            result, chrom, start, end, pos_col=pos_col, chrom_col=chrom_col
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
