"""DataFrame validation engine for pyLocusZoom.

Declares the rule vocabulary (:class:`ColumnSpec`, :class:`RangeRule`) and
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
class RangeRule:
    """A single numeric-range constraint on one column."""

    column: str
    min_val: Optional[float] = None
    max_val: Optional[float] = None
    exclusive_min: bool = False
    exclusive_max: bool = False


@dataclass(frozen=True)
class NumericField:
    """A complete numeric domain, applied whenever this column is supplied."""

    column: str
    domain: Literal["finite", "whole", "position"]
    optional: bool = False

    def validate(self, values: pd.Series) -> None:
        """Check one-based positions or the non-null values of a real field."""
        if self.domain == "position":
            absolute_positions(values, self.column, allow_strings=False)
            return
        present = values.dropna().infer_objects()
        if present.empty:
            return
        if (
            not is_numeric_dtype(present)
            or is_bool_dtype(present)
            or is_complex_dtype(present)
            or not np.isfinite(present).all()
        ):
            raise ValidationError(
                f"Column '{self.column}' must contain finite real numbers"
            )
        if self.domain == "whole" and present.mod(1).ne(0).any():
            raise ValidationError(f"Column '{self.column}' must contain whole numbers")


@dataclass(frozen=True)
class ColumnSpec:
    """Declarative validation contract for one DataFrame family.

    Each field names the columns a rule applies to. :func:`check` runs the
    rules in a fixed order and raises ``error_class`` if any fails.

    Args:
        name: Dataset name used in error messages (e.g. "GWAS").
        required: Columns that must exist.
        numeric: Columns that must have a numeric dtype.
        not_null: Columns that must contain no nulls.
        ranges: Numeric-range constraints applied in order.
        pvalue: The p-value column. It must be numeric, and every value
            null, non-numeric or outside the domain is rejected, as the
            ``"loader"`` row of ``_data.P_VALUE_POLICY`` says; do not list it
            under ``numeric`` or ``not_null`` as well.
        ordering: ``(lower, upper)`` pairs where lower must never exceed upper.
            Both columns are compared as numbers whatever their dtype, and a
            value that is no number is rejected. The error names the first
            five offending index labels.
        non_empty: Reject a frame with no rows, before any column rule runs.
        error_class: Exception raised on failure.
        fields: Numeric fields with their own presence and domain rules.
        optional: Columns allowed to be absent but unambiguous when present.
    """

    name: str
    required: Tuple[str, ...] = ()
    numeric: Tuple[str, ...] = ()
    not_null: Tuple[str, ...] = ()
    ranges: Tuple[RangeRule, ...] = ()
    pvalue: Optional[str] = None
    ordering: Tuple[Tuple[str, str], ...] = ()
    non_empty: bool = False
    error_class: Type[ValidationError] = ValidationError
    fields: Tuple[NumericField, ...] = ()
    optional: Tuple[str, ...] = ()


def _range_errors(
    df: pd.DataFrame, rule: RangeRule, non_numeric: Set[str]
) -> List[str]:
    """Report the range faults in one column, skipping what cannot be compared.

    pandas raises ``TypeError`` comparing a non-numeric column to a numeric
    bound, which would mask the structured error.
    """
    if rule.column not in df.columns or rule.column in non_numeric:
        return []

    values = df[rule.column].dropna()
    bounds = (
        (rule.min_val, "<=" if rule.exclusive_min else "<"),
        (rule.max_val, ">=" if rule.exclusive_max else ">"),
    )
    return [
        f"Column '{rule.column}': {count} values {symbol} {bound}"
        for bound, symbol in bounds
        if bound is not None and (count := _COMPARE[symbol](values, bound).sum()) > 0
    ]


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


def _value_errors(df: pd.DataFrame, spec: ColumnSpec) -> List[str]:
    """Collect independent faults and skip dependent rules on invalid values."""
    errors: List[str] = []
    non_numeric: Set[str] = set()
    numeric = spec.numeric if spec.pvalue is None else (*spec.numeric, spec.pvalue)
    for col in numeric:
        if col in df.columns and not is_numeric_dtype(df[col]):
            errors.append(f"Column '{col}' must be numeric, got {df[col].dtype}")
            non_numeric.add(col)

    for field in spec.fields:
        col = field.column
        if col in df.columns and col not in non_numeric:
            try:
                field.validate(df[col])
            except ValidationError as exc:
                errors.append(str(exc))
                non_numeric.add(col)

    for col in spec.not_null:
        if col in df.columns:
            null_count = df[col].isna().sum()
            if null_count > 0:
                errors.append(f"Column '{col}' has {null_count} null values")

    for rule in spec.ranges:
        errors.extend(_range_errors(df, rule, non_numeric))

    if (
        spec.pvalue is not None
        and spec.pvalue in df.columns
        and spec.pvalue not in non_numeric
    ):
        errors.extend(
            parse_pvalues(
                df[spec.pvalue], allow_zero=P_VALUE_POLICY["loader"].allow_zero
            ).faults(spec.pvalue)
        )

    errors.extend(_ordering_errors(df, spec, non_numeric))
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
    errors: List[str] = []
    required = dict.fromkeys(
        (*spec.required, *(f.column for f in spec.fields if not f.optional))
    )
    referenced = {
        *required,
        *spec.optional,
        *spec.numeric,
        *spec.not_null,
        *(f.column for f in spec.fields),
        *(r.column for r in spec.ranges),
        *(col for pair in spec.ordering for col in pair),
    }
    if spec.pvalue is not None:
        referenced.add(spec.pvalue)
    duplicate = df.columns[df.columns.duplicated()].intersection(list(referenced))
    if len(duplicate):
        raise spec.error_class(
            f"{spec.name} validation failed: contains duplicate columns {duplicate.tolist()}"
        )

    if spec.non_empty and df.empty:
        errors.append("is empty — no rows to plot")

    missing = [col for col in required if col not in df.columns]
    if missing:
        errors.append(f"Missing columns: {missing}. Available: {list(df.columns)}")
    errors.extend(_value_errors(df, spec))

    if errors:
        raise spec.error_class(
            f"{spec.name} validation failed:\n"
            + "\n".join(f"  - {error}" for error in errors)
        )
