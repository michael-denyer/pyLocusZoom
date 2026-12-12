"""Shared intake for standalone and regional LD matrices."""

from collections.abc import Iterable, Mapping
from typing import List, Optional, Union

import numpy as np
import pandas as pd

from .exceptions import ValidationError


def _snp_labels(axis: Iterable, name: str) -> pd.Index:
    """CSV integer row IDs and text column IDs must compare the same way."""
    if not pd.api.types.is_list_like(axis, allow_sets=False) or isinstance(
        axis, (Mapping, pd.DataFrame)
    ):
        raise ValidationError(f"{name} must be an ordered sequence of SNP IDs")
    values = []
    for value in axis:
        if not pd.api.types.is_scalar(value) or pd.isna(value):
            raise ValidationError(
                f"{name} must contain one non-null SNP ID per variant"
            )
        values.append(str(value))
    labels = pd.Index(values)
    if not labels.is_unique or any(not value.strip() for value in values):
        raise ValidationError(f"{name} must contain unique, nonempty SNP IDs")
    return labels


def _positional(axis: pd.Index) -> bool:
    """An explicit integer ID index can have the same values as a default axis."""
    return (
        isinstance(axis, pd.RangeIndex)
        and axis.name is None
        and axis.equals(pd.RangeIndex(len(axis)))
    )


def prepare_ld_matrix(
    matrix: Union[pd.DataFrame, np.ndarray], snp_ids: Optional[List[str]]
) -> tuple[np.ndarray, List[str]]:
    """Resolve a square matrix and exactly one SNP id per row and column.

    Missing ids come from a DataFrame's index, or array row numbers.
    Raises ValidationError when the matrix has no SNPs or the shape and ids
    do not agree.
    """
    data = np.asarray(matrix)
    if data.ndim != 2 or data.shape[0] != data.shape[1]:
        raise ValidationError(f"ld_matrix must be square, got shape {data.shape}")
    if data.shape[0] == 0:
        raise ValidationError(
            f"ld_matrix must contain at least one SNP, got shape {data.shape}"
        )
    labels = None
    rows = pd.RangeIndex(data.shape[0]).astype(str)
    if isinstance(matrix, pd.DataFrame):
        rows = _snp_labels(matrix.index, "LD matrix rows")
        cols = _snp_labels(matrix.columns, "LD matrix columns")
        named_rows = not _positional(matrix.index)
        named_cols = not _positional(matrix.columns)
        if named_rows or named_cols:
            labels = rows if named_rows else cols
        # A lone labelled axis describes both dimensions in their current
        # order, even when its IDs happen to be a permutation of 0..n-1.
        # Preserve alignment of sliced numeric ranges when inferring IDs.
        numeric_ranges = (
            snp_ids is None
            and isinstance(matrix.index, pd.RangeIndex)
            and isinstance(matrix.columns, pd.RangeIndex)
        )
        if (named_rows and named_cols or numeric_ranges) and not rows.equals(cols):
            order = cols.get_indexer(rows)
            if (order >= 0).all():
                data = data[:, order]
                labels = rows
            elif named_rows and named_cols:
                raise ValidationError("LD matrix row and column SNP IDs must match")
    if snp_ids is None:
        return data, rows.tolist()
    supplied = _snp_labels(snp_ids, "snp_ids")
    if data.shape[0] != len(supplied):
        raise ValidationError(
            f"snp_ids length ({len(supplied)}) does not match matrix "
            f"dimension ({data.shape[0]})"
        )
    if labels is not None and not labels.equals(supplied):
        raise ValidationError(
            "snp_ids must match the LD matrix SNP labels in row order"
        )
    return data, supplied.tolist()
