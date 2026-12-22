"""One figure plan for every plot family, and the one function that renders it.

A figure is an ordered list of panels laid out on a grid, plus the policy
that applies to the figure as a whole: its size, the label on the shared x
axis, spans highlighted across every panel, a title, and the layout
fractions.  Each plotter validates its input, prepares one panel value per
cell, and hands a :class:`FigurePlan` to :func:`render_figure`, which is the
only code above ``backends/`` that creates a figure or finalizes its layout.
"""

from dataclasses import dataclass
from numbers import Real
from typing import Any, List, Literal, Optional, Protocol, Sequence, Tuple

from .backends.base import PlotBackend
from .exceptions import ValidationError


class Panel(Protocol):
    """A prepared panel that draws itself onto one backend axis."""

    def draw(self, backend: PlotBackend, ax: Any) -> None: ...


@dataclass(frozen=True)
class RegionHighlight:
    """A vertical span drawn across every panel, in x-axis coordinates."""

    start: float
    end: float
    color: str
    alpha: float


@dataclass(frozen=True)
class FigurePlan:
    """Everything one figure needs beyond what its panels draw.

    Attributes:
        panels: Panels in row-major cell order.
        figsize: Figure size as (width, height) in inches.
        height_ratios: Relative row heights, or None for equal rows.
        n_cols: Columns in the grid; one gives a vertical stack.
        width_ratios: Relative column widths for a grid, or None for equal.
        sharex: Whether stacked panels share their x axis.
        xlabel: Label for the bottom panel's x axis, or None for none.
        mb_xaxis: Whether every x axis reads in megabases.
        highlights: Spans highlighted across every panel.
        suptitle: Figure-level title, or None for none.
        footer: Small italic line under every panel, or None for none.
        first_panel_title: Title set on the first panel once every panel is
            drawn, for figures that title their top panel rather than the
            figure.
        title_fontsize: Size of ``suptitle`` and ``first_panel_title``.
        title_fontweight: Weight of ``suptitle`` and ``first_panel_title``.
        top: Fraction of the figure height the panels extend to.
        hspace: Vertical space between panels as a fraction of panel height,
            or None for just enough that no panel's title meets the tick
            labels of the panel above.
    """

    panels: Sequence[Panel]
    figsize: Tuple[float, float]
    height_ratios: Optional[List[float]] = None
    n_cols: int = 1
    width_ratios: Optional[List[float]] = None
    sharex: bool = True
    xlabel: Optional[str] = None
    mb_xaxis: bool = False
    highlights: Sequence[RegionHighlight] = ()
    suptitle: Optional[str] = None
    footer: Optional[str] = None
    first_panel_title: Optional[str] = None
    title_fontsize: int = 14
    title_fontweight: Literal["bold", "normal"] = "bold"
    top: float = 0.95
    hspace: Optional[float] = 0.08

    def validated_row_count(self) -> int:
        """Check the size, the grid and its ratios before allocating any axes."""
        if not self.panels:
            raise ValidationError("Figure plan must contain at least one panel")
        # Only the numbers: matplotlib also reads a unit, as in (30, 12, "cm").
        if self.figsize is not None and any(
            isinstance(side, Real) and not 0 < side < float("inf")
            for side in self.figsize
        ):
            raise ValidationError(
                f"figsize must be positive and finite, got {self.figsize}"
            )
        if type(self.n_cols) is not int or self.n_cols < 1:
            raise ValidationError("n_cols must be a positive integer")
        rows, remainder = divmod(len(self.panels), self.n_cols)
        if remainder:
            raise ValidationError(
                f"{len(self.panels)} panels do not fill complete rows of {self.n_cols}"
            )
        for name, ratios, count in (
            ("height_ratios", self.height_ratios, rows),
            ("width_ratios", self.width_ratios, self.n_cols),
        ):
            if ratios is not None and (
                len(ratios) != count
                or any(
                    isinstance(r, bool)
                    or not isinstance(r, Real)
                    or not 0 < r < float("inf")
                    for r in ratios
                )
            ):
                raise ValidationError(
                    f"{name} must have {count} positive finite values"
                )
        return rows


def render_figure(backend: PlotBackend, plan: FigurePlan) -> Any:
    """Create the figure a plan describes, draw its panels, and finalize it.

    Raises:
        ValidationError: If the size, the grid or its ratios are invalid, or the
            backend does not return one axis per panel.
    """
    fig, axes = _create_figure(backend, plan)
    if len(axes) != len(plan.panels):
        raise ValidationError(
            f"Backend returned {len(axes)} axes for {len(plan.panels)} panels"
        )
    for ax, panel in zip(axes, plan.panels):
        panel.draw(backend, ax)

    # The label goes on before the tick format: plotly writes layout keys in
    # insertion order, so swapping these two changes every regional export.
    if plan.xlabel is not None:
        backend.set_xlabel(axes[-1], plan.xlabel)
    if plan.mb_xaxis:
        for ax in axes:
            backend.format_xaxis_mb(ax)
    for span in plan.highlights:
        backend.add_region_highlight(
            axes, span.start, span.end, color=span.color, alpha=span.alpha
        )
    if plan.first_panel_title:
        backend.set_title(
            axes[0],
            plan.first_panel_title,
            fontsize=plan.title_fontsize,
            fontweight=plan.title_fontweight,
        )
    if plan.suptitle:
        backend.set_suptitle(
            fig,
            plan.suptitle,
            fontsize=plan.title_fontsize,
            fontweight=plan.title_fontweight,
        )
    backend.finalize_layout(fig, top=plan.top, hspace=plan.hspace)
    # After the layout, so the backend can grow the bottom margin it just set.
    if plan.footer:
        backend.set_footer(fig, plan.footer)
    return fig


def _create_figure(backend: PlotBackend, plan: FigurePlan) -> Tuple[Any, List[Any]]:
    """Create a vertical stack for a one-column plan, or a grid."""
    n_rows = plan.validated_row_count()
    if plan.n_cols == 1:
        return backend.create_figure(
            height_ratios=plan.height_ratios or [1.0] * n_rows,
            figsize=plan.figsize,
            sharex=plan.sharex,
        )
    return backend.create_figure_grid(
        n_rows=n_rows,
        n_cols=plan.n_cols,
        width_ratios=plan.width_ratios,
        height_ratios=plan.height_ratios,
        figsize=plan.figsize,
    )
