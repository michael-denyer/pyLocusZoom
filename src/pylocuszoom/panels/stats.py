"""PheWAS and forest panels, each of which draws itself."""

from dataclasses import dataclass
from typing import Any, Hashable, Optional, Tuple, Union

import numpy as np
import pandas as pd

from .._data import prepare_pvalue_data
from ..backends.base import PlotBackend
from ..colors import (
    FOREST_MARKER_COLOR,
    UNCATEGORISED_COLOR,
    get_phewas_category_palette,
)
from ..exceptions import PheWASValidationError
from ..schemas import Canonical
from ._shared import add_significance_line

UNCATEGORISED = "Uncategorised"


def _phewas_groups(
    df: pd.DataFrame,
) -> Tuple[pd.DataFrame, dict[Hashable, str]]:
    """Assign every PheWAS row a drawing group and give each group a colour.

    Args:
        df: Validated PheWAS results.

    Returns:
        A sorted copy carrying ``_group``, and one hex colour per group.
    """
    if "category" in df:
        df = df.sort_values(["category", Canonical.P])
        df["_group"] = df["category"].astype(object).fillna(UNCATEGORISED)
        return df, get_phewas_category_palette(df["_group"].unique().tolist())
    df = df.sort_values(Canonical.P)
    df["_group"] = UNCATEGORISED
    return df, {UNCATEGORISED: UNCATEGORISED_COLOR}


def _effect_markers(data: pd.DataFrame, effect_null: float) -> pd.Series:
    """Give each PheWAS row the marker its effect direction is drawn with.

    Args:
        data: Validated PheWAS results.
        effect_null: Reference value for the direction of the effect.

    Returns:
        ``"^"`` for an effect at or above the reference, ``"v"`` for one below, and
        ``"o"`` for a missing effect or when there is no effect column.
    """
    if "effect" not in data:
        return pd.Series("o", index=data.index)
    effects = data["effect"]
    above = effects.ge(effect_null).to_numpy(dtype=bool, na_value=False)
    below = effects.lt(effect_null).to_numpy(dtype=bool, na_value=False)
    return pd.Series(
        np.select([above, below], ["^", "v"], default="o"),
        index=data.index,
    )


# Draw order of the effect markers within a category.
_MARKER_ORDER = ("o", "^", "v")


@dataclass(frozen=True)
class PhewasPanel:
    """Prepared PheWAS panel.

    ``data`` is in drawing order and carries ``_group``, ``_marker`` and
    ``y_pos``; ``palette`` gives one colour per group.
    """

    data: pd.DataFrame
    palette: dict[Hashable, str]
    variant_id: str
    significance_threshold: Optional[float]

    @classmethod
    def from_frame(
        cls,
        df: pd.DataFrame,
        *,
        variant_id: str,
        phenotype_col: str,
        p_col: str,
        category_col: Optional[str],
        effect_col: Optional[str],
        significance_threshold: Optional[float],
        effect_null: float = 0.0,
    ) -> "PhewasPanel":
        """Select every input role before computing scores or drawing columns."""
        roles = {"phenotype": df[phenotype_col], Canonical.P: df[p_col]}
        if category_col is not None:
            roles["category"] = df[category_col]
        if effect_col is not None:
            roles["effect"] = df[effect_col]
        scored = prepare_pvalue_data(
            pd.DataFrame(roles).reset_index(drop=True),
            Canonical.P,
            "phewas",
            source_p_col=p_col,
            error_class=PheWASValidationError,
        )
        data, palette = _phewas_groups(scored)
        data["_marker"] = _effect_markers(data, effect_null)
        data["y_pos"] = range(len(data))
        return cls(
            data=data,
            palette=palette,
            variant_id=variant_id,
            significance_threshold=significance_threshold,
        )

    def draw(self, backend: PlotBackend, ax: Any) -> None:
        """Draw one scatter per category, the significance line, and the axes."""
        df = self.data
        for group, group_data in df.groupby("_group", sort=False):
            for marker in _MARKER_ORDER:
                subset = group_data[group_data["_marker"] == marker]
                if subset.empty:
                    continue
                backend.scatter(
                    ax,
                    subset["neglog10p"],
                    subset["y_pos"],
                    colors=self.palette[group],
                    sizes=60,
                    marker=marker,
                    edgecolor="black",
                    linewidth=0.5,
                    zorder=2,
                )
        add_significance_line(
            backend, ax, self.significance_threshold, axis="x", alpha=0.7
        )
        backend.set_xlabel(ax, r"$-\log_{10}$ P")
        backend.set_ylabel(ax, "Phenotype")
        backend.set_ylim(ax, -0.5, len(df) - 0.5)
        backend.set_yticks(
            ax, df["y_pos"].tolist(), df["phenotype"].tolist(), fontsize=8
        )
        backend.set_title(ax, f"PheWAS: {self.variant_id}")


@dataclass(frozen=True)
class ForestPanel:
    """Prepared forest panel.

    The study series are kept in input order, with the first study on top.
    """

    studies: pd.Series
    effects: pd.Series
    lower: pd.Series
    upper: pd.Series
    sizes: Union[float, pd.Series]
    null_value: float
    effect_label: str
    variant_id: str

    @classmethod
    def from_frame(
        cls,
        df: pd.DataFrame,
        *,
        variant_id: str,
        study_col: str,
        effect_col: str,
        ci_lower_col: str,
        ci_upper_col: str,
        weight_col: Optional[str],
        null_value: float,
        effect_label: str,
    ) -> "ForestPanel":
        """Lay out a validated forest frame and size its markers by weight."""
        if weight_col is not None:
            weights = df[weight_col]
            weight_range = weights.max() - weights.min()
            sizes = (
                40 + (weights - weights.min()) / weight_range * 160
                if weight_range > 0
                else 120
            )
        else:
            sizes = 80
        return cls(
            studies=df[study_col],
            effects=df[effect_col],
            lower=df[ci_lower_col],
            upper=df[ci_upper_col],
            sizes=sizes,
            null_value=null_value,
            effect_label=effect_label,
            variant_id=variant_id,
        )

    def draw(self, backend: PlotBackend, ax: Any) -> None:
        """Draw the confidence intervals, effect markers, null line, and axes."""
        y = pd.Series(range(len(self.studies) - 1, -1, -1), index=self.studies.index)
        backend.errorbar_h(
            ax,
            x=self.effects,
            y=y,
            xerr_lower=self.effects - self.lower,
            xerr_upper=self.upper - self.effects,
            color="black",
            linewidth=1.5,
            capsize=3,
            zorder=2,
        )
        backend.scatter(
            ax,
            self.effects,
            y,
            colors=FOREST_MARKER_COLOR,
            sizes=self.sizes,
            marker="s",
            edgecolor="black",
            linewidth=0.5,
            zorder=3,
        )
        backend.axvline(
            ax, x=self.null_value, color="grey", linestyle="--", linewidth=1, alpha=0.7
        )
        backend.set_xlabel(ax, self.effect_label)
        backend.set_ylim(ax, -0.5, len(y) - 0.5)
        x_min = min(self.lower.min(), self.null_value)
        x_max = max(self.upper.max(), self.null_value)
        padding = (x_max - x_min) * 0.1
        backend.set_xlim(ax, x_min - padding, x_max + padding)
        backend.set_yticks(ax, y.tolist(), self.studies.tolist(), fontsize=10)
        backend.set_title(ax, f"Forest Plot: {self.variant_id}")
