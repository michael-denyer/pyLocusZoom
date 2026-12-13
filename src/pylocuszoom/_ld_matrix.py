"""Shared intake for standalone and regional LD matrices."""

from collections.abc import Iterable, Mapping, Set
from typing import List, Optional, Union

import numpy as np
import pandas as pd

from .exceptions import ValidationError


def ordered_snp_ids(axis: Iterable, name: str = "snp_ids") -> Iterable:
    """Reject unordered input before a config or a panel converts it to a list."""
    if not pd.api.types.is_list_like(axis) or isinstance(
        axis, (Mapping, Set, pd.DataFrame)
    ):
        raise ValidationError(f"{name} must be an ordered sequence of SNP IDs")
    return axis


def _snp_labels(axis: Iterable, name: str) -> pd.Index:
    """Return an axis as unique, nonempty SNP ID strings.

    Args:
        axis: Ordered sequence of SNP IDs, such as a matrix index.
        name: What the axis is, for the error message.

    Raises:
        ValidationError: If the axis is not an ordered sequence of unique,
            nonempty, non-null IDs.
    """
    values = []
    for value in ordered_snp_ids(axis, name):
        if not pd.api.types.is_scalar(value) or pd.isna(value):
            raise ValidationError(
                f"{name} must contain one non-null SNP ID per variant"
            )
        values.append(str(value))
    labels = pd.Index(values)
    if not labels.is_unique or any(not value.strip() for value in values):
        raise ValidationError(f"{name} must contain unique, nonempty SNP IDs")
    return labels


def heatmap_tick_labels(
    snp_ids: List[str], display_names: Optional[Mapping[str | int, str]]
) -> List[str]:
    """Resolve tick text by SNP ID after aligning the matrix and its axes."""
    if display_names is None:
        return snp_ids
    if not isinstance(display_names, Mapping):
        raise ValidationError("display_names must map each SNP ID to a name")
    keys = list(display_names)
    ids = _snp_labels(keys, "display_names keys")
    if set(ids) != set(snp_ids):
        raise ValidationError("display_names keys must match the matrix SNP IDs")
    by_id = {snp: display_names[key] for snp, key in zip(ids, keys, strict=True)}
    labels = [by_id[snp] for snp in snp_ids]
    if any(not isinstance(label, str) or not label.strip() for label in labels) or len(
        set(labels)
    ) != len(labels):
        raise ValidationError(
            "display_names must give each SNP a unique, nonempty name"
        )
    return labels


def _positional(axis: pd.Index) -> bool:
    """Report whether an axis is the unnamed default 0..n-1 RangeIndex."""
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
        # Explicit IDs give a positional axis its order. Otherwise infer IDs
        # from the rows, including when pandas has permuted numeric columns.
        align_columns = snp_ids is None or (named_rows and named_cols)
        if align_columns and not rows.equals(cols):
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
            "snp_ids must match the LD matrix SNP labels in row order. To label a "
            "plot_ld_heatmap figure with other names, pass display_names as a "
            "mapping from SNP IDs to tick labels."
        )
    return data, supplied.tolist()
