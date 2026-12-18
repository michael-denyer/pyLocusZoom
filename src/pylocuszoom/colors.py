"""Every colour this library draws with.

Implements LocusZoom-style coloring based on R² linkage disequilibrium values.
Colors match the locuszoomr R package color scheme.

This module owns the palette: no other module in ``src/pylocuszoom`` outside
``backends/`` holds a hex literal, and ``tests/test_colors.py`` fails if one
appears. A theme change is an edit here rather than a grep across the package.
"""

import math
from numbers import Real
from typing import Hashable, List, NamedTuple, Optional, Sequence, TypeVar

import pandas as pd

from .exceptions import ValidationError

_Bin = TypeVar("_Bin")
_Category = TypeVar("_Category", bound=Hashable)


def _is_missing(value: Optional[float]) -> bool:
    """Check if value is None or NaN."""
    return bool(pd.api.types.is_scalar(value) and pd.isna(value))


def _cyclic_color(colors: List[str], idx: int) -> str:
    """Index into a color palette, cycling back to the start past its end.

    Args:
        colors: Ordered palette to index into.
        idx: Zero-based position; values past the palette length wrap around.

    Returns:
        Hex color code string.
    """
    return colors[idx % len(colors)]


# =============================================================================
# LD Bins (NamedTuple for self-documenting access)
# =============================================================================


class LDBin(NamedTuple):
    """LD bin definition with threshold, label, and color."""

    threshold: float
    label: str
    color: str


LD_BINS: tuple[LDBin, ...] = (
    LDBin(0.8, "0.8 - 1.0", "#FF0000"),  # red
    LDBin(0.6, "0.6 - 0.8", "#FFA500"),  # orange
    LDBin(0.4, "0.4 - 0.6", "#00CD00"),  # green3
    LDBin(0.2, "0.2 - 0.4", "#00EEEE"),  # cyan2
    LDBin(0.0, "0.0 - 0.2", "#4169E1"),  # royalblue
)

# One neutral grey for "this point carries no value", whatever the value was.
NO_DATA_COLOR = "#BEBEBE"
LD_NA_COLOR = NO_DATA_COLOR  # the LD-specific name for the same grey
LD_NA_LABEL = "NA"

# Lead SNP color (purple diamond)
LEAD_SNP_COLOR = "#7D26CD"  # purple3

# Fine-mapping/SuSiE credible set colors
# Colors for up to 10 credible sets, matching locuszoomr style
CREDIBLE_SET_COLORS: List[str] = [
    "#FF7F00",  # orange (CS1)
    "#1F78B4",  # blue (CS2)
    "#33A02C",  # green (CS3)
    "#E31A1C",  # red (CS4)
    "#6A3D9A",  # purple (CS5)
    "#B15928",  # brown (CS6)
    "#FB9A99",  # pink (CS7)
    "#A6CEE3",  # light blue (CS8)
    "#B2DF8A",  # light green (CS9)
    "#FDBF6F",  # light orange (CS10)
]

# PIP line color (when not showing credible sets)
PIP_LINE_COLOR = "#FF7F00"  # orange

# =============================================================================
# eQTL Effect Bins (NamedTuple for self-documenting access)
# =============================================================================


class EQTLBin(NamedTuple):
    """eQTL effect bin with range, label, and color."""

    min_val: float
    max_val: float
    label: str
    color: str


# The outermost bins are open-ended: every effect beyond ±0.3 lands in them,
# however large, so their labels name no outer edge.

# Positive effects (upward triangles)
EQTL_POSITIVE_BINS: tuple[EQTLBin, ...] = (
    EQTLBin(0.3, math.inf, "≥ 0.3", "#8B1A1A"),  # dark red/maroon
    EQTLBin(0.2, 0.3, "0.2 : 0.3", "#FF6600"),  # orange
    EQTLBin(0.1, 0.2, "0.1 : 0.2", "#FFB347"),  # light orange
    EQTLBin(0.0, 0.1, "0.0 : 0.1", "#FFDAB9"),  # peach puff (near-zero positive)
)
# Negative effects (downward triangles)
EQTL_NEGATIVE_BINS: tuple[EQTLBin, ...] = (
    EQTLBin(-0.1, 0.0, "-0.1 : 0.0", "#B0E0E6"),  # powder blue (near-zero negative)
    EQTLBin(-0.2, -0.1, "-0.2 : -0.1", "#66CDAA"),  # medium aquamarine
    EQTLBin(-0.3, -0.2, "-0.3 : -0.2", "#4682B4"),  # steel blue
    EQTLBin(-math.inf, -0.3, "≤ -0.3", "#00008B"),  # dark blue
)


def _first_at_or_above(value: float, bins: Sequence[_Bin], lower: str) -> _Bin:
    """Return the first bin whose lower bound ``value`` reaches, else the last.

    The bins are ordered outermost first, so a value beyond the outermost
    boundary lands in the outermost bin rather than raising.

    Args:
        value: The number to bin.
        bins: Bins ordered by descending lower bound.
        lower: Field on each bin holding its inclusive lower bound.
    """
    return next((b for b in bins if getattr(b, lower) <= value), bins[-1])


def _find_eqtl_bin(effect: float) -> EQTLBin:
    """Find the eQTL bin for a given effect size.

    Args:
        effect: Effect size (beta coefficient). Must not be None/NaN.

    Returns:
        The bin the effect falls in. The positive bins are half-open upwards
        and the negative ones downwards, mirroring around zero, so the two
        branches compare against their lower bound differently.
    """
    if effect >= 0:
        return _first_at_or_above(effect, EQTL_POSITIVE_BINS, "min_val")
    return next(
        (b for b in EQTL_NEGATIVE_BINS if effect > b.min_val), EQTL_NEGATIVE_BINS[-1]
    )


def get_eqtl_color(effect: Optional[float]) -> str:
    """Get color based on eQTL effect size.

    Args:
        effect: Effect size (beta coefficient).

    Returns:
        Hex color code string.
    """
    if effect is None or _is_missing(effect):
        return LD_NA_COLOR
    return _find_eqtl_bin(effect).color


# Single-precision LD reaches a few float32 ulps (2**-23) past 0 and 1.
_R2_ROUND_OFF = 1e-6


def _find_ld_bin(r2: float) -> LDBin:
    """Find the LD bin for a given R-squared value.

    Args:
        r2: R² value (must not be None/NaN).

    Returns:
        Matching LDBin.
    """
    if (
        isinstance(r2, bool)
        or not isinstance(r2, Real)
        or not -_R2_ROUND_OFF <= r2 <= 1 + _R2_ROUND_OFF
    ):
        raise ValidationError(
            f"LD R² must be a real number in [0, 1], allowing {_R2_ROUND_OFF:g} "
            f"of round-off, got {r2!r}"
        )
    return _first_at_or_above(r2, LD_BINS, "threshold")


def get_ld_color(r2: Optional[float]) -> str:
    """Get LocusZoom-style color based on LD R² value.

    Uses the locuszoomr R package color scheme:
    - 0.8-1.0: red
    - 0.6-0.8: orange
    - 0.4-0.6: green
    - 0.2-0.4: cyan
    - 0.0-0.2: blue
    - NA: grey

    Args:
        r2: R² value between 0 and 1, allowing 1e-6 of round-off, or NaN
            for missing LD.

    Returns:
        Hex color code string.

    Example:
        >>> get_ld_color(0.85)
        '#FF0000'
        >>> get_ld_color(0.5)
        '#00CD00'
        >>> get_ld_color(float('nan'))
        '#BEBEBE'
    """
    if r2 is None or _is_missing(r2):
        return LD_NA_COLOR
    return _find_ld_bin(r2).color


def get_ld_bin(r2: Optional[float]) -> str:
    """Get LD bin label for categorical coloring.

    Args:
        r2: R² value between 0 and 1, allowing 1e-6 of round-off, or NaN
            for missing LD.

    Returns:
        Bin label string (e.g., "0.8 - 1.0" or "NA").

    Example:
        >>> get_ld_bin(0.85)
        '0.8 - 1.0'
        >>> get_ld_bin(float('nan'))
        'NA'
    """
    if r2 is None or _is_missing(r2):
        return LD_NA_LABEL
    return _find_ld_bin(r2).label


def get_ld_color_palette() -> dict[str, str]:
    """Get color palette mapping bin labels to colors.

    Returns:
        Dictionary mapping bin labels to hex colors, suitable for
        use with seaborn or matplotlib.

    Example:
        >>> palette = get_ld_color_palette()
        >>> palette["0.8 - 1.0"]
        '#FF0000'
    """
    palette = {ld_bin.label: ld_bin.color for ld_bin in LD_BINS}
    palette[LD_NA_LABEL] = LD_NA_COLOR
    return palette


def get_credible_set_color(cs_id: int) -> str:
    """Get color for a credible set.

    Args:
        cs_id: Credible set ID (1-indexed).

    Returns:
        Hex color code string.

    Example:
        >>> get_credible_set_color(1)
        '#FF7F00'
    """
    if cs_id < 1:
        return LD_NA_COLOR
    return _cyclic_color(CREDIBLE_SET_COLORS, cs_id - 1)


# PheWAS category colors - distinct colors for phenotype categories
PHEWAS_CATEGORY_COLORS: List[str] = [
    "#E41A1C",  # red
    "#377EB8",  # blue
    "#4DAF4A",  # green
    "#984EA3",  # purple
    "#FF7F00",  # orange
    "#FFFF33",  # yellow
    "#A65628",  # brown
    "#F781BF",  # pink
    "#999999",  # grey
    "#66C2A5",  # teal
    "#FC8D62",  # salmon
    "#8DA0CB",  # periwinkle
]


def get_phewas_category_color(category_idx: int) -> str:
    """Get color for a PheWAS category by index.

    Args:
        category_idx: Zero-indexed category number.

    Returns:
        Hex color code string.
    """
    return _cyclic_color(PHEWAS_CATEGORY_COLORS, category_idx)


def get_phewas_category_palette(
    categories: List[_Category],
) -> dict[_Category, str]:
    """Get color palette mapping category names to colors.

    Args:
        categories: List of unique category names.

    Returns:
        Dictionary mapping category names to hex colors.
    """
    return {cat: get_phewas_category_color(i) for i, cat in enumerate(categories)}


# =============================================================================
# LD Heatmap Colors
# =============================================================================

# White-to-red gradient for R² heatmaps (0 = white, 1 = red)
LD_HEATMAP_COLORS: List[str] = ["#FFFFFF", "#FF0000"]

# Highlight colors for lead and secondary SNPs in heatmaps
LEAD_SNP_HIGHLIGHT_COLOR = "#FF0000"  # red border/outline for lead SNP
SECONDARY_HIGHLIGHT_COLOR = "#0000FF"  # blue for other highlighted SNPs

# =============================================================================
# Colocalization Effect Direction Colors
# =============================================================================

# Colors for effect direction agreement in colocalization plots
EFFECT_CONGRUENT_COLOR = "#4DAF4A"  # green - same direction
EFFECT_INCONGRUENT_COLOR = "#E41A1C"  # red - opposite direction

# =============================================================================
# Gene Track
# =============================================================================

# Strand-specific gene body colors (distinct from the LD palette)
STRAND_COLORS: dict[Optional[str], str] = {
    "+": "#DAA520",  # goldenrod for forward strand
    "-": "#6BB3FF",  # light blue for reverse strand
    None: "#999999",  # light grey if no strand info
}

# Strand arrows drawn over the gene body, one shade apart so both read on
# their own body colour.
STRAND_ARROW_COLORS: dict[str, str] = {"+": "#000000", "-": "#333333"}

# Gene name drawn above the gene body
GENE_LABEL_COLOR = "#000000"

# Footer line under a figure's panels
FOOTER_COLOR = "#808080"

# =============================================================================
# Regional Panel Overlays
# =============================================================================

# Recombination rate overlay on the secondary axis
RECOMB_COLOR = "#7FCDFF"  # light blue

# SNP labels drawn over the association panel
SNP_LABEL_COLOR = "#333333"
# Leader line from a moved SNP label back to its point
SNP_LABEL_LEADER_COLOR = "#808080"

# eQTL markers when no effect sizes are available to bin
EQTL_MARKER_COLOR = "#FF6B6B"

# =============================================================================
# QQ and Statistical Panels
# =============================================================================

QQ_POINT_COLOR = "#1f77b4"
QQ_CI_COLOR = "#CCCCCC"

# PheWAS points whose category column is blank
UNCATEGORISED_COLOR = "#4169E1"

# Forest plot effect markers
FOREST_MARKER_COLOR = "#4169E1"
