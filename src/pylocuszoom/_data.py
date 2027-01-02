"""Shared plot-data intake policy."""

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from numbers import Real
from types import MappingProxyType
from typing import List, Literal, Mapping, Optional, Type, cast

import numpy as np
import pandas as pd

from .exceptions import ValidationError
from .logging import logger

P_VALUE_FLOOR = 1e-300
# Upper bound of the p-value domain, shared with the "pvalue" domain of
# validation.Column so strict validation and plot-time intake cannot drift apart.
P_VALUE_MAX = 1.0


def validate_threshold(
    value: float,
    *,
    parameter: str = "threshold",
    error_class: Type[ValidationError] = ValidationError,
) -> float:
    """Return a real probability suitable for a logarithmic significance line."""
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not 0 < value <= P_VALUE_MAX
        or float(value) == 0
    ):
        raise error_class(
            f"{parameter} must be a finite real number in (0, 1], got {value!r}"
        )
    return float(value)


PValueFamily = Literal[
    "regional", "genome-wide", "qq", "eqtl", "phewas", "coloc", "loader"
]


@dataclass(frozen=True)
class PValuePolicy:
    """How one family treats a p-value that is null, non-numeric or out of range.

    Attributes:
        allow_zero: An exact zero is a valid p-value, clipped to
            ``P_VALUE_FLOOR``, rather than outside the ``(0, 1]`` domain.
        reject_invalid: An invalid p-value raises instead of dropping its row.
    """

    allow_zero: bool
    reject_invalid: bool


# The one statement of each family's p-value policy (ADR-0010). The families
# that draw many variants drop a few bad rows with a warning; the ones that
# draw one row per result or merge two sources reject them, because a dropped
# row there is a missing result.
P_VALUE_POLICY: Mapping[PValueFamily, PValuePolicy] = MappingProxyType(
    {
        # Regional association panels.
        "regional": PValuePolicy(allow_zero=True, reject_invalid=False),
        # Manhattan (including categorical), stacked and Miami panels.
        "genome-wide": PValuePolicy(allow_zero=True, reject_invalid=False),
        "qq": PValuePolicy(allow_zero=False, reject_invalid=False),
        # The regional eQTL panel.
        "eqtl": PValuePolicy(allow_zero=False, reject_invalid=False),
        "phewas": PValuePolicy(allow_zero=False, reject_invalid=True),
        "coloc": PValuePolicy(allow_zero=False, reject_invalid=True),
        # Every loader, through the "pvalue" domain of validation.Column.
        "loader": PValuePolicy(allow_zero=False, reject_invalid=True),
    }
)


def _parse_position(value: object) -> int:
    """Parse text and mixed object keys without rounding through float64."""
    try:
        number = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValidationError("invalid position") from exc
    if not number.is_finite() or not 1 <= number < 2**63 or number != int(number):
        raise ValidationError("invalid position")
    return int(number)


def absolute_positions(
    values: pd.Series,
    column: str,
    *,
    error_class: Type[ValidationError] = ValidationError,
    allow_strings: bool = True,
) -> pd.Series:
    """Normalize a join key to finite, positive, one-based integer positions.

    Args:
        values: The position column, which may carry numeric strings.
        column: Its name, for the error message.
        error_class: Exception raised for an invalid position.
        allow_strings: Accept numeric strings for sources such as overlap keys.

    Returns:
        Positions represented as signed 64-bit integers.

    Raises:
        ValidationError: If any value cannot represent an absolute position.
    """
    numeric = pd.api.types.is_numeric_dtype(values)
    if not numeric and not allow_strings and not values.empty:
        raise error_class(f"Column '{column}' must be numeric, got {values.dtype}")
    message = (
        f"Absolute positions in {column!r} must be finite positive integers below 2**63"
    )
    if not numeric:
        try:
            return pd.Series(
                [_parse_position(value) for value in values],
                index=values.index,
                name=values.name,
                dtype="int64",
            )
        except ValueError as exc:
            raise error_class(message) from exc
    positions = values
    if (
        pd.api.types.is_bool_dtype(positions)
        or pd.api.types.is_complex_dtype(positions)
        or positions.isna().any()
        or not np.isfinite(positions).all()
        or not positions.between(1, 2**63, inclusive="left").all()
        or (
            not pd.api.types.is_integer_dtype(positions)
            and positions.mod(1).ne(0).any()
        )
    ):
        if missing := int(values.isna().sum()):
            message += f". Column '{column}' has {missing} null values"
        if not pd.api.types.is_complex_dtype(positions) and (
            low := int((positions <= 0).sum())
        ):
            message += f". Column '{column}': {low} values <= 0"
        raise error_class(message)
    return positions.astype("int64")


@dataclass(frozen=True)
class ParsedPValues:
    """The rows to retain and the reasons other rows failed, from one parse."""

    numeric: pd.Series
    valid: pd.Series
    allow_zero: bool
    nulls: int
    invalid: int
    low: int
    high: int

    def faults(self, column: str) -> List[str]:
        """Report each kind of fault for strict intake."""
        counts = (
            (self.nulls, f"Column '{column}' has {self.nulls} null values"),
            (
                self.invalid,
                f"Column '{column}' has {self.invalid} non-numeric values (expected real p-values)",
            ),
            (
                self.low,
                f"Column '{column}': {self.low} values {'<' if self.allow_zero else '<='} 0",
            ),
            (self.high, f"Column '{column}': {self.high} values > {P_VALUE_MAX:g}"),
        )
        return [message for count, message in counts if count]

    def warn_dropped(self) -> None:
        """Explain why a permissive family is dropping rows."""
        if self.nulls:
            logger.warning("Found {} NaN p-values, filtering out", self.nulls)
        if self.invalid:
            logger.warning(
                "Found {} non-numeric or non-real p-values, filtering out", self.invalid
            )
        if self.low or self.high:
            logger.warning(
                "Found {} p-values outside {} range, filtering out",
                self.low + self.high,
                "[0, 1]" if self.allow_zero else "(0, 1]",
            )


def _real_value(value: object) -> object:
    """Prevent pandas from coercing a mixed object column to complex."""
    if isinstance(value, (complex, np.complexfloating)):
        return value.real if value.imag == 0 else np.nan
    return value


def parse_pvalues(values: pd.Series, *, allow_zero: bool) -> ParsedPValues:
    """Classify real values before any float conversion or logarithm."""
    nulls = int(values.isna().sum())
    if isinstance(values.dtype, pd.CategoricalDtype):
        # Inspect the actual values before numeric coercion can drop imaginary parts.
        values = values.astype(object)
    if pd.api.types.is_complex_dtype(values):
        # pandas promotes an entire real column for a single complex entry.
        array = values.to_numpy()
        numeric = pd.Series(array.real, index=values.index).where(array.imag == 0)
    else:
        if pd.api.types.is_object_dtype(values):
            values = values.map(_real_value)
        numeric = pd.to_numeric(values, errors="coerce")
    low = numeric < 0 if allow_zero else numeric <= 0
    high = numeric > P_VALUE_MAX
    return ParsedPValues(
        numeric,
        numeric.notna() & ~low & ~high,
        allow_zero,
        nulls,
        int(numeric.isna().sum()) - nulls,
        int(low.sum()),
        int(high.sum()),
    )


def neglog10(pvalues: pd.Series) -> pd.Series:
    """Return ``-log10(p)``, clipping p at the plotting floor."""
    clipped = pvalues.astype("float64").clip(lower=P_VALUE_FLOOR)
    # numpy's stubs say a ufunc on a Series returns an array; it returns a Series.
    return -cast(pd.Series, np.log10(clipped))


def prepare_pvalue_data(
    df: pd.DataFrame,
    p_col: str,
    family: PValueFamily,
    *,
    out_col: Optional[str] = "neglog10p",
    source_p_col: Optional[str] = None,
    on_empty: Optional[str] = None,
    error_class: Type[ValidationError] = ValidationError,
) -> pd.DataFrame:
    """Return a copy with valid p-values and a finite ``-log10(p)`` column.

    Null, non-numeric and out-of-range p-values are dropped or rejected as
    ``family``'s row of :data:`P_VALUE_POLICY` says. Tiny valid values are
    clipped before taking ``-log10``.

    Args:
        df: Frame holding the p-value column.
        p_col: Name of the p-value column.
        family: The plot family, which selects the policy.
        out_col: Name of the transformed column to write, or None to skip it.
        source_p_col: Caller-facing column name for errors after projection.
        on_empty: Message to raise when no row survives filtering. None
            returns the empty frame instead, which the regional path relies on.
        error_class: Exception raised when the policy rejects a p-value.

    Returns:
        A filtered copy with numeric ``p_col`` and the transformed ``out_col``.

    Raises:
        ValidationError: If the policy rejects an invalid p-value, or if
            nothing survives and ``on_empty`` names a message.
    """
    policy = P_VALUE_POLICY[family]
    parsed = parse_pvalues(df[p_col], allow_zero=policy.allow_zero)
    if policy.reject_invalid:
        faults = parsed.faults(source_p_col if source_p_col is not None else p_col)
        if faults:
            raise error_class(
                f"Invalid p-values for a {family} plot:\n"
                + "\n".join(f"  - {fault}" for fault in faults)
            )
    else:
        parsed.warn_dropped()

    result = df.loc[parsed.valid].copy()
    valid_values = parsed.numeric.loc[parsed.valid]
    result[p_col] = valid_values
    clipped = int((valid_values < P_VALUE_FLOOR).sum())
    if clipped:
        logger.debug("Clipping {} p-values below {}", clipped, P_VALUE_FLOOR)
    if out_col is not None:
        result[out_col] = neglog10(valid_values)
    if len(result) < len(df):
        logger.debug(
            "P-value filtering removed {} of {} rows", len(df) - len(result), len(df)
        )
    if result.empty and on_empty is not None:
        raise ValidationError(on_empty)
    return result
