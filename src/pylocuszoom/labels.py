"""SNP label placement for regional association plots.

Provides automatic labeling of top significant SNPs with:
- SNP ID (rs number)
- Automatic overlap avoidance (if adjustText installed)
"""

from typing import List, Optional, cast

import pandas as pd
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.text import Annotation

from pylocuszoom._label_data import select_label_candidates
from pylocuszoom.colors import SNP_LABEL_COLOR, SNP_LABEL_LEADER_COLOR
from pylocuszoom.exceptions import ValidationError
from pylocuszoom.logging import logger
from pylocuszoom.schemas import Canonical


def add_snp_labels(
    ax: Axes,
    df: pd.DataFrame,
    pos_col: str = Canonical.POS,
    neglog10p_col: str = "neglog10p",
    rs_col: str = Canonical.RS,
    label_top_n: int = 5,
    max_label_length: int = 15,
    adjust: bool = True,
    lead_pos: Optional[int] = None,
    region_span: Optional[int] = None,
    min_label_distance: float = 0.05,
) -> List[Annotation]:
    """Add text labels to top SNPs in the regional plot.

    Labels the most significant SNPs with their SNP ID (rs number).
    When a lead SNP position is provided, nearby non-lead SNPs are
    excluded to avoid overlapping connector lines.

    Args:
        ax: Matplotlib axes object.
        df: DataFrame with SNP data. Must have the specified position,
            neglog10p, and rs columns.
        pos_col: Column name for position.
        neglog10p_col: Column name for -log10(p-value).
        rs_col: Column name for SNP ID.
        label_top_n: Number of top SNPs to label.
        max_label_length: Maximum label length before truncation.
        adjust: If True, run adjustText immediately. If False, caller must
            call adjust_snp_labels() after setting axis limits.
        lead_pos: Position of the lead/index SNP. Non-lead SNPs closer
            than ``min_label_distance * region_span`` base pairs are skipped.
            The lead SNP is identified by exact position match.
        region_span: Width of the visible region in base pairs. Must be
            positive for filtering to take effect; filtering is skipped
            without it.
        min_label_distance: Minimum distance from lead SNP as a fraction
            of ``region_span``. Non-lead SNPs closer than this are not
            labeled. Defaults to 0.05 (5%). Must be between 0 and 1.

    Returns:
        List of matplotlib text annotation objects.

    Example:
        >>> fig, ax = plt.subplots()
        >>> # ... plot your data ...
        >>> texts = add_snp_labels(ax, df, label_top_n=5)
    """
    if neglog10p_col not in df.columns:
        raise ValidationError(
            f"Column '{neglog10p_col}' not found in DataFrame. "
            "Ensure -log10(p) values are calculated before calling add_snp_labels."
        )

    eligible = select_label_candidates(
        df,
        pos_col=pos_col,
        lead_pos=lead_pos,
        region_span=region_span,
        min_label_distance=min_label_distance,
    )
    top_snps = eligible.nlargest(label_top_n, neglog10p_col)

    texts = []
    used_labels = set()  # Track used labels to avoid duplicates

    for _, snp in top_snps.iterrows():
        x = snp[pos_col]
        y = snp[neglog10p_col]

        # Use SNP ID as label
        label = str(snp[rs_col])

        # Skip duplicate labels
        if label in used_labels:
            continue
        used_labels.add(label)

        # Truncate long labels
        if len(label) > max_label_length:
            label = label[: max_label_length - 3] + "..."

        # Add text annotation centered above marker
        text = ax.annotate(
            label,
            xy=(x, y),
            xytext=(0, 7),
            textcoords="offset points",
            fontsize=6,
            fontweight="bold",
            color=SNP_LABEL_COLOR,
            ha="center",
            va="bottom",
            zorder=15,
            bbox=dict(
                boxstyle="round,pad=0.2",
                facecolor="white",
                edgecolor="none",
                alpha=0.8,
            ),
        )
        texts.append(text)

    if adjust:
        adjust_snp_labels(ax, texts)

    return texts


def adjust_snp_labels(ax: Axes, texts: List[Annotation]) -> None:
    """Adjust SNP label positions to avoid overlaps.

    Labels stay inside the axes, and a label moved away from its SNP gets a
    thin grey leader line back to it.

    This function should be called AFTER all axis limits have been set,
    as adjustText needs to know the final plot bounds to position labels
    correctly within the visible area.

    Args:
        ax: Matplotlib axes object.
        texts: List of text annotation objects from add_snp_labels().

    Example:
        >>> texts = add_snp_labels(ax, df, adjust=False)
        >>> ax.set_xlim(start, end)
        >>> ax.set_ylim(0, max_y)
        >>> adjust_snp_labels(ax, texts)
    """
    if len(texts) <= 1:
        return

    try:
        from adjustText import adjust_text
    except ImportError:
        logger.warning(
            "adjustText not installed - SNP labels may overlap. "
            "Install with: pip install adjustText"
        )
        return

    # adjustText reads every position through the first text's transform, but
    # each label's offset-points transform is anchored at its own SNP, so move
    # them all onto the data transform before handing them over.
    # pylocuszoom draws on top-level Figures, never SubFigures.
    cast(Figure, ax.figure).draw_without_rendering()
    for text in texts:
        display_xy = text.get_transform().transform(text.get_position())
        text.anncoords = "data"
        # Matplotlib takes any length-2 array here.
        text.set_position(ax.transData.inverted().transform(display_xy))  # ty: ignore[invalid-argument-type]

    snp_x = [text.xy[0] for text in texts]
    snp_y = [text.xy[1] for text in texts]
    adjust_text(
        texts,
        ax=ax,
        x=snp_x,
        y=snp_y,
        target_x=snp_x,
        target_y=snp_y,
        expand=(1.5, 1.5),
        arrowprops=dict(arrowstyle="-", color=SNP_LABEL_LEADER_COLOR, lw=0.5),
    )
