"""DataFrame validation engine for pyLocusZoom.

Declares the rule vocabulary (:class:`ColumnSpec`, :class:`Column`) and
runs it against a frame with :func:`check`, accumulating every fault before
raising. The families the rules describe live in ``schemas.py``.
"""

import operator
from dataclasses import dataclass
from typing import List, Literal, Optional, Set, Tuple, Type

import numpy as np
import pandas as pd
from pandas.api.types import is_bool_dtype, is_complex_dtype, is_numeric_dtype

from ._data import P_VALUE_POLICY, absolute_positions, parse_pvalues
from .exceptions import ValidationError

_COMPARE = {
    "<": operator.lt,
    "<=": operator.le,
    ">": operator.gt,
    ">=": operator.ge,
}


@dataclass(frozen=True)
class Column:
    """Every rule one column must satisfy.

    Args:
        name: Column name.
        domain: What the values must be. ``"any"`` checks nothing.
            ``"numeric"`` needs a numeric dtype, and ``"whole"`` finite whole
            numbers in one. ``"finite"`` needs finite real numbers in any
            dtype. ``"position"`` needs a one-based genomic position on every
            row, and ``"pvalue"`` what the ``"loader"`` row of
            ``_data.P_VALUE_POLICY`` says. Both of those reject nulls and set
            their own bounds, so leave ``nullable`` and the bounds unset.
        required: Whether the frame must carry the column. An optional column
            must be unambiguous, and meet its rules, when present.
        nullable: Whether the column may contain nulls.
        low: Lowest allowed value.
        high: Highest allowed value.
        exclusive: Whether ``low`` and ``high`` are themselves out of range.
    """

    name: str
    domain: Literal["any", "numeric", "finite", "whole", "position", "pvalue"] = "any"
    required: bool = True
    nullable: bool = True
    low: Optional[float] = None
    high: Optional[float] = None
    exclusive: bool = False

    def type_fault(self, values: pd.Series) -> Optional[str]:
        """Report values that are not the numbers ``domain`` asks for.

        This is the one fault that stops a column from being compared, with
        its own bounds or with another column.
        """
        if self.domain == "position":
            try:
                absolute_positions(values, self.name, allow_strings=False)
            except ValidationError as exc:
                return str(exc)
            return None
        needs_dtype = self.domain in ("numeric", "whole", "pvalue")
        if needs_dtype and not is_numeric_dtype(values):
            return f"Column '{self.name}' must be numeric, got {values.dtype}"
        if self.domain in ("finite", "whole"):
            return self._real_number_fault(values.dropna().infer_objects())
        return None

    def _real_number_fault(self, present: pd.Series) -> Optional[str]:
        if present.empty:
            return None
        if (
            not is_numeric_dtype(present)
            or is_bool_dtype(present)
            or is_complex_dtype(present)
            or not np.isfinite(present).all()
        ):
            return f"Column '{self.name}' must contain finite real numbers"
        if self.domain == "whole" and present.mod(1).ne(0).any():
            return f"Column '{self.name}' must contain whole numbers"
        return None

    def null_fault(self, values: pd.Series) -> Optional[str]:
        """Report the nulls in a column that allows none."""
        if self.nullable or not (null_count := values.isna().sum()):
            return None
        return f"Column '{self.name}' has {null_count} null values"

    def range_faults(self, values: pd.Series) -> List[str]:
        """Report values out of range, in a column with no type fault.

        pandas raises ``TypeError`` comparing a non-numeric column to a numeric
        bound, which would mask the structured error.
        """
        if self.domain == "pvalue":
            allow_zero = P_VALUE_POLICY["loader"].allow_zero
            return parse_pvalues(values, allow_zero=allow_zero).faults(self.name)
        present = values.dropna()
        bounds = (
            (self.low, "<=" if self.exclusive else "<"),
            (self.high, ">=" if self.exclusive else ">"),
        )
        return [
            f"Column '{self.name}': {count} values {symbol} {bound}"
            for bound, symbol in bounds
            if bound is not None
            and (count := _COMPARE[symbol](present, bound).sum()) > 0
        ]


@dataclass(frozen=True)
class ColumnSpec:
    """Declarative validation contract for one DataFrame family.

    Args:
        name: Dataset name used in error messages (e.g. "GWAS").
        columns: One declaration per column, or one per role when the caller
            names one column for two roles. The missing-column error lists the
            required ones in this order.
        ordering: ``(lower, upper)`` pairs where lower must never exceed upper.
            Both columns are compared as numbers whatever their dtype, and a
            value that is no number is rejected. A pair is skipped when either
            column has a type fault. The error names the first five offending
            index labels.
        non_empty: Reject a frame with no rows, before any column rule runs.
        error_class: Exception raised on failure.
    """

    name: str
    columns: Tuple[Column, ...] = ()
    ordering: Tuple[Tuple[str, str], ...] = ()
    non_empty: bool = False
    error_class: Type[ValidationError] = ValidationError


def resolve_column(
    df: pd.DataFrame,
    column: Optional[str],
    *,
    parameter: str,
    optional_default: Optional[str] = None,
    frame: str = "the data",
    missing_hint: str = "",
    error_class: Type[ValidationError] = ValidationError,
) -> Optional[str]:
    """Resolve a column the caller named, or None when the feature is off.

    The one owner of "named means required". A column the caller names must
    be in the frame. The exception is a canonical default for an optional
    feature (``rs``, ``cs``, ``category``): left at that default, a frame
    without the column simply draws without the feature.

    Args:
        df: The frame the column should be in.
        column: The caller's column name, or None for the feature off.
        parameter: The option that named the column, for the error message.
        optional_default: The canonical name that may be absent, if any.
        frame: What the frame is, for the error message.
        missing_hint: Additional guidance when the named column is absent.
        error_class: Exception raised for a missing named column.

    Returns:
        ``column`` if the frame carries it, else None when ``column`` is None
        or the absent optional default.

    Raises:
        ValidationError: If a named column is missing or ambiguous.
    """
    if column is not None and column in df.columns[df.columns.duplicated()]:
        raise error_class(f"{parameter}='{column}' names duplicate columns in {frame}")
    if column is None or column in df.columns:
        return column
    if column == optional_default:
        return None
    raise error_class(
        f"{parameter}='{column}' names no column of {frame}. "
        f"Available: {list(df.columns)}" + (f". {missing_hint}" if missing_hint else "")
    )


def _ordering_errors(
    df: pd.DataFrame, spec: ColumnSpec, non_numeric: Set[str]
) -> List[str]:
    """Compare as numbers even for columns without an explicit dtype rule."""
    errors: List[str] = []
    for lower_col, upper_col in spec.ordering:
        if any(
            col not in df.columns or col in non_numeric
            for col in (lower_col, upper_col)
        ):
            continue
        # Coerced because a spec may order columns it never declared numeric:
        # strings would compare lexicographically, mixed types raise TypeError.
        coerced = {
            col: pd.to_numeric(df[col], errors="coerce")
            for col in (lower_col, upper_col)
        }
        for col, values in coerced.items():
            unparsed = (values.isna() & df[col].notna()).sum()
            if unparsed > 0:
                errors.append(f"Column '{col}' has {unparsed} non-numeric values")
                non_numeric.add(col)
        if non_numeric.intersection(coerced):
            continue
        inverted = df.index[coerced[lower_col] > coerced[upper_col]]
        if len(inverted) > 0:
            labels = ", ".join(map(str, inverted[:5]))
            if len(inverted) > 5:
                labels += ", ..."
            errors.append(
                f"{len(inverted)} rows have {lower_col} > {upper_col} (index {labels})"
            )

    return errors


def check(df: pd.DataFrame, spec: ColumnSpec) -> None:
    """Validate ``df`` against ``spec``, accumulating all faults before raising.

    Args:
        df: DataFrame to validate.
        spec: The validation contract to apply.

    Raises:
        ValidationError: If any rule fails. The concrete type is
            ``spec.error_class``.
    """
    referenced = {
        *(column.name for column in spec.columns),
        *(col for pair in spec.ordering for col in pair),
    }
    duplicate = df.columns[df.columns.duplicated()].intersection(list(referenced))
    if len(duplicate):
        raise spec.error_class(
            f"{spec.name} validation failed: contains duplicate columns {duplicate.tolist()}"
        )

    errors: List[str] = []
    if spec.non_empty and df.empty:
        errors.append("is empty — no rows to plot")

    required = dict.fromkeys(column.name for column in spec.columns if column.required)
    missing = [col for col in required if col not in df.columns]
    if missing:
        errors.append(f"Missing columns: {missing}. Available: {list(df.columns)}")

    present = [
        (column, df[column.name])
        for column in spec.columns
        if column.name in df.columns
    ]
    type_faults = {
        column.name: fault
        for column, values in present
        if (fault := column.type_fault(values))
    }
    errors.extend(type_faults.values())
    errors.extend(
        fault for column, values in present if (fault := column.null_fault(values))
    )
    for column, values in present:
        if column.name not in type_faults:
            errors.extend(column.range_faults(values))
    errors.extend(_ordering_errors(df, spec, set(type_faults)))

    if errors:
        raise spec.error_class(
            f"{spec.name} validation failed:\n"
            + "\n".join(f"  - {error}" for error in errors)
        )
