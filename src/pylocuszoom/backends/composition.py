"""Backend-neutral figure composition above the rendering seam.

Legend construction lives here as pure functions that produce backend-neutral
``LegendEntry`` specs. Backends implement a single ``add_legend`` primitive that
renders a list of entries natively, so the bin-iteration and swatch policy is
owned once instead of duplicated in every adapter.

The same rule applies to any geometry a backend would otherwise recompute:
``recombination_steps`` turns a map into step-line vertices,
``render_recombination_overlay`` drives the secondary-axis primitives, and
``heatmap_highlight_rects`` decides where a SNP highlight is drawn, leaving
each adapter to draw plain rectangles. ``draw_ld_heatmap`` is the one draw
sequence both LD heatmap panels use.
"""

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Callable, List, Optional, Sequence, Tuple

from ..colors import (
    EFFECT_CONGRUENT_COLOR,
    EFFECT_INCONGRUENT_COLOR,
    EQTL_NEGATIVE_BINS,
    EQTL_POSITIVE_BINS,
    LD_BINS,
    LD_HEATMAP_COLORS,
    LD_NA_COLOR,
    LEAD_SNP_COLOR,
    RECOMB_COLOR,
    EQTLBin,
    LDBin,
    get_credible_set_color,
)
from ..schemas import RECOMBINATION_RATE_HEADROOM

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd

    from .base import PlotBackend


@dataclass(frozen=True)
class LegendEntry:
    """One backend-neutral legend entry.

    ``marker`` uses the same vocabulary as ``scatter(marker=...)``: ``"patch"``
    for a filled swatch, or a marker code (``"D"``, ``"^"``, ``"v"``, ``"o"``)
    for a point marker, or ``"line"`` for a short line drawn with
    ``linestyle`` and ``linewidth``, which take the ``axhline`` vocabulary.
    Backends map these to their native symbols.
    """

    label: str
    color: str
    marker: str = "patch"
    edgecolor: Optional[str] = None
    linestyle: str = "-"
    linewidth: float = 1.0


# Mathtext, so matplotlib renders an italic r with a true superscript. The
# interactive backends run legend titles through convert_latex_to_unicode and
# show "r²".
LD_LEGEND_TITLE = r"$r^2$"


def ld_legend_entries(
    ld_bins: Sequence[LDBin] = LD_BINS,
    lead_snp_color: str = LEAD_SNP_COLOR,
) -> List[LegendEntry]:
    """Lead-SNP marker followed by one swatch per LD r^2 bin."""
    entries = [LegendEntry("Lead SNP", lead_snp_color, marker="D")]
    entries.extend(LegendEntry(b.label, b.color, marker="patch") for b in ld_bins)
    return entries


def effect_legend_entries() -> List[LegendEntry]:
    """Colocalization effect-direction categories."""
    return [
        LegendEntry("Same direction", EFFECT_CONGRUENT_COLOR, marker="o"),
        LegendEntry("Opposite direction", EFFECT_INCONGRUENT_COLOR, marker="o"),
        LegendEntry("Missing effect", LD_NA_COLOR, marker="o"),
    ]


def eqtl_legend_entries(
    positive_bins: Sequence[EQTLBin] = EQTL_POSITIVE_BINS,
    negative_bins: Sequence[EQTLBin] = EQTL_NEGATIVE_BINS,
) -> List[LegendEntry]:
    """eQTL effect-size bins: up-triangles positive, down-triangles negative."""
    entries = [LegendEntry(b.label, b.color, marker="^") for b in positive_bins]
    entries.extend(LegendEntry(b.label, b.color, marker="v") for b in negative_bins)
    return entries


def finemapping_legend_entries(
    credible_sets: Sequence[int],
    get_color: Callable[[int], str] = get_credible_set_color,
) -> List[LegendEntry]:
    """One marker per credible set."""
    return [
        LegendEntry(f"CS{cs_id}", get_color(cs_id), marker="o")
        for cs_id in credible_sets
    ]


def threshold_label(threshold: float) -> str:
    """Label a p-value threshold as ``P = 5e-08``.

    Uses the fewest mantissa digits that still read back as the same number,
    so ``5e-8`` is ``P = 5e-08`` and ``2.5e-6`` is ``P = 2.5e-06`` rather
    than a rounded ``P = 2e-06``. A threshold that needs more than three
    significant figures, such as ``0.05 / 3``, is shown to three.

    Args:
        threshold: P-value the line is drawn at.

    Returns:
        The legend label.
    """
    for digits in range(3):
        text = f"{threshold:.{digits}e}"
        # Tolerance for float noise: 0.05 / 1_000_000 is not exactly 5e-08.
        if math.isclose(float(text), threshold, rel_tol=1e-9):
            break
    return f"P = {text}"


def threshold_legend_entries(
    lines: Sequence[Tuple[float, str]], *, linestyle: str, linewidth: float
) -> List[LegendEntry]:
    """One line swatch per threshold line, least stringent threshold first.

    Args:
        lines: ``(p-value, colour)`` of each line a panel draws.
        linestyle: Linestyle the lines are drawn with.
        linewidth: Width the lines are drawn with.

    Returns:
        One entry per line, ordered by descending p-value.
    """
    return [
        LegendEntry(
            threshold_label(threshold),
            color,
            marker="line",
            linestyle=linestyle,
            linewidth=linewidth,
        )
        for threshold, color in sorted(lines, key=lambda line: -line[0])
    ]


def recombination_steps(
    recomb_df: "pd.DataFrame", start: int, end: int
) -> "pd.DataFrame":
    """Vertices of a recombination map's rate as a step line over ``[start, end]``.

    A map row's ``rate`` covers the interval from its ``pos`` to the next
    row's, as in HapMap-style maps, so the line holds each rate flat and
    steps at each map position. A window edge between two map positions
    carries the rate held there. The line does not extend before the first
    map position or past the last, where the map has no rate.

    Args:
        recomb_df: Map rows with ``pos`` and ``rate`` columns, in any order.
        start: Left edge of the window (bp).
        end: Right edge of the window (bp).

    Returns:
        DataFrame of ``pos`` and ``rate`` vertices, two per step, or an empty
        frame when the window does not overlap the map.
    """
    import numpy as np
    import pandas as pd

    from ..recombination import map_rows_covering

    rows = map_rows_covering(
        recomb_df[["pos", "rate"]].dropna(subset=["pos"]), start, end
    )
    if len(rows) < 2:
        return pd.DataFrame({"pos": [], "rate": []})
    edges = np.clip(rows["pos"].infer_objects().to_numpy(), start, end)
    rates = rows["rate"].to_numpy(dtype="float64", na_value=np.nan)
    return pd.DataFrame(
        {
            "pos": np.column_stack([edges[:-1], edges[1:]]).ravel(),
            "rate": np.repeat(rates[:-1], 2),
        }
    )


def render_recombination_overlay(
    backend: "PlotBackend",
    ax: object,
    recomb_df: "pd.DataFrame",
    start: int,
    end: int,
) -> None:
    """Draw a recombination-rate track on a backend's secondary axis.

    Draws ``recombination_steps`` of ``recomb_df`` over ``[start, end]`` and
    drives the backend's secondary axis. ``create_twin_axis`` returns a handle
    that is both a drawing target for ``fill_between`` and ``line`` and the
    subject of the two ``*_secondary`` axis calls, so the composition is
    identical across backends. Each observed span is filled independently so
    closing a fill polygon cannot draw through an interval with no rate.
    """
    region = recombination_steps(recomb_df, start, end)
    missing_rate = region["rate"].isna()
    if missing_rate.all():
        return
    secondary = backend.create_twin_axis(ax)
    for _, span in region.loc[~missing_rate].groupby(missing_rate.cumsum(), sort=False):
        backend.fill_between(
            secondary, span["pos"], 0, span["rate"], color=RECOMB_COLOR, alpha=0.15
        )
    backend.line(
        secondary,
        region["pos"],
        region["rate"],
        color=RECOMB_COLOR,
        linewidth=2.5,
        alpha=0.8,
    )
    max_rate = region["rate"].max()
    backend.set_secondary_ylim(
        secondary, 0, max(max_rate * RECOMBINATION_RATE_HEADROOM, 10)
    )
    backend.set_secondary_ylabel(
        secondary, "Recombination rate (cM/Mb)", color="black", fontsize=9
    )


def mb_tick_precision(step_bp: float) -> int:
    """Decimal places needed to distinguish ticks at the given bp spacing."""
    return max(2, math.ceil(math.log10(1e6 / max(1.0, step_bp))))


def mb_tick_positions(
    x_min_bp: float, x_max_bp: float
) -> Tuple[List[float], List[str]]:
    """Tick positions and labels for a genomic axis labelled in megabases.

    Narrow windows get a base-pair tick ladder, labelled to the required
    precision in megabases. Wider views use the usual two decimal places.

    Args:
        x_min_bp: Left edge of the axis in base pairs.
        x_max_bp: Right edge of the axis in base pairs.

    Returns:
        Tuple of (tick positions in base pairs, tick labels in Mb).
    """
    span_bp = x_max_bp - x_min_bp
    if span_bp < 250_000:
        target = max(1.0, span_bp / 5)
        scale = 10 ** math.floor(math.log10(target))
        step = next(
            multiple * scale for multiple in (1, 2, 5, 10) if multiple * scale >= target
        )
        first = math.ceil(x_min_bp / step) * step
        last = math.floor(x_max_bp / step) * step
        positions = [float(tick) for tick in range(first, last + 1, step)]
        precision = mb_tick_precision(step)
        return positions, [f"{pos / 1e6:.{precision}f}" for pos in positions]

    x_min_mb, x_max_mb = x_min_bp / 1e6, x_max_bp / 1e6
    span_mb = x_max_mb - x_min_mb
    for limit, step in ((0.5, 0.1), (2, 0.25), (5, 0.5), (20, 2)):
        if span_mb <= limit:
            tick_step = step
            break
    else:
        tick_step = 5

    first_tick = math.ceil(x_min_mb / tick_step) * tick_step
    tickvals_mb = []
    tick = first_tick
    while tick <= x_max_mb + tick_step / 2:
        tickvals_mb.append(tick)
        tick += tick_step
    return [v * 1e6 for v in tickvals_mb], [f"{v:.2f}" for v in tickvals_mb]


def lower_triangle(matrix: "np.ndarray") -> "np.ndarray":
    """Mask a symmetric matrix's upper triangle, keeping the diagonal.

    An LD matrix is symmetric, so a heatmap shows one half of it. Masking above
    the seam means every backend receives data already in the shape it draws,
    rather than each reimplementing the mask.

    Args:
        matrix: 2D array of values, typically an LD matrix.

    Returns:
        A masked copy whose entries above the diagonal are masked out.
    """
    import numpy as np

    mask = np.triu(np.ones_like(matrix, dtype=bool), k=1)
    return np.ma.array(matrix, mask=mask)


def heatmap_highlight_cells(snp_idx: int, n_snps: int) -> List[Tuple[int, int]]:
    """Cells to outline when marking one SNP in a lower-triangular LD heatmap.

    Walks the SNP's row left of the diagonal, then its column below the
    diagonal, so every returned cell lies in the rendered half of the matrix.

    Args:
        snp_idx: Index of the SNP to highlight (0-indexed, must be < n_snps).
        n_snps: Total number of SNPs in the matrix (must be > 0).

    Returns:
        List of ``(x, y)`` matrix index pairs, row cells before column cells.

    Raises:
        ValueError: If snp_idx is out of bounds or n_snps < 1.
    """
    if n_snps < 1 or snp_idx < 0 or snp_idx >= n_snps:
        raise ValueError(f"Invalid snp_idx={snp_idx} for n_snps={n_snps}")
    cells = [(j, snp_idx) for j in range(snp_idx + 1)]
    cells.extend((snp_idx, i) for i in range(snp_idx + 1, n_snps))
    return cells


def cell_edges(coords: Sequence[float]) -> List[Tuple[float, float]]:
    """Left and right boundary of each heatmap cell, at midpoints between centres.

    A heatmap places one cell per coordinate, so a cell reaches halfway to each
    neighbour. The outer cells mirror the gap on their populated side.

    Args:
        coords: Cell centres along one axis, in ascending order.

    Returns:
        One ``(low, high)`` boundary pair per coordinate.
    """
    if len(coords) == 1:
        return [(coords[0] - 0.5, coords[0] + 0.5)]
    mids = [(a + b) / 2 for a, b in zip(coords, coords[1:])]
    first = coords[0] - (mids[0] - coords[0])
    last = coords[-1] + (coords[-1] - mids[-1])
    bounds = [first, *mids, last]
    return list(zip(bounds, bounds[1:]))


def heatmap_highlight_rects(
    snp_idx: int, x_coords: Sequence[float], y_coords: Sequence[float]
) -> List[Tuple[float, float, float, float]]:
    """Outline rectangles marking one SNP in a lower-triangular LD heatmap.

    Args:
        snp_idx: Index of the SNP to highlight (0-indexed, must be < n_snps).
        x_coords: Cell centres along the x-axis, one per SNP.
        y_coords: Cell centres along the y-axis, one per SNP.

    Returns:
        One ``(x, y, width, height)`` rectangle per highlighted cell, in the
        same data coordinates the heatmap was drawn in.

    Raises:
        ValueError: If snp_idx is out of bounds or x_coords is empty.
    """
    cells = heatmap_highlight_cells(snp_idx, len(x_coords))
    x_edges, y_edges = cell_edges(x_coords), cell_edges(y_coords)
    rects = []
    for x, y in cells:
        (x0, x1), (y0, y1) = x_edges[x], y_edges[y]
        rects.append((x0, y0, x1 - x0, y1 - y0))
    return rects


def draw_ld_heatmap(
    backend: "PlotBackend",
    ax: Any,
    matrix: "np.ndarray",
    x_coords: Sequence[float],
    *,
    metric: str,
    show_colorbar: bool,
    outlines: Sequence[Tuple[int, str]],
) -> None:
    """Draw an LD matrix's lower triangle, its colour scale and SNP outlines.

    Rows run bottom to top at ``0 .. n - 1``; columns sit at ``x_coords``,
    which are genomic positions in a regional figure and matrix indices in a
    standalone one.

    Args:
        backend: Backend to draw with.
        ax: Panel to draw on.
        matrix: Square LD matrix, one row and column per SNP.
        x_coords: Cell centre of each SNP along the x axis.
        metric: ``"r2"`` or ``"dprime"``, which titles the colour scale.
        show_colorbar: Whether to draw the colour scale.
        outlines: ``(snp_index, colour)`` for each SNP to outline, drawn in
            order.
    """
    y_coords = list(range(len(x_coords)))
    label = "R²" if metric == "r2" else "D'"
    backend.add_heatmap(
        ax,
        data=lower_triangle(matrix),
        x_coords=list(x_coords),
        y_coords=y_coords,
        cmap_colors=LD_HEATMAP_COLORS,
        vmin=0.0,
        vmax=1.0,
        colorbar_label=label if show_colorbar else None,
    )
    for snp_index, color in outlines:
        for x0, y0, width, height in heatmap_highlight_rects(
            snp_index, x_coords, y_coords
        ):
            backend.add_rectangle(
                ax,
                (x0, y0),
                width,
                height,
                facecolor=None,
                edgecolor=color,
                linewidth=2,
                zorder=10,
            )
