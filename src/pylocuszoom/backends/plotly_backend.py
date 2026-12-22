"""Plotly backend for pyLocusZoom.

Interactive backend with hover tooltips and zoom/pan capabilities.
"""

import html
import math
from typing import Any, List, Literal, Optional, Sequence, Tuple, Union

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from ..colors import FOOTER_COLOR, LD_NA_COLOR
from ..exceptions import ValidationError
from . import convert_latex_to_unicode, register_backend
from ._coerce import (
    broadcast,
    marker_colors,
    marker_diameter,
    normalize_ratios,
    pixels,
)
from .composition import LegendEntry, mb_tick_positions
from .hover import HoverData, plotly_hovertemplate
from .plotly_layout import (
    _Panel,
    _SecondaryAxis,
    configure_legend,
    next_legend_key,
    secondary_axis_key,
    x_range,
)

# Style mappings (matplotlib -> Plotly)
_MARKER_SYMBOLS = {
    "o": "circle",
    "D": "diamond",
    "s": "square",
    "^": "triangle-up",
    "v": "triangle-down",
}
_DASH_MAP = {
    "-": "solid",
    "--": "dash",
    ":": "dot",
    "-.": "dashdot",
}
_AXIS_STYLE = dict(
    showgrid=False,
    showline=True,
    linecolor="black",
    ticks="outside",
    zeroline=False,
)

# Side and bottom margins, as fractions of the figure. No caller has ever
# varied them, so they are this backend's own layout policy rather than part
# of the finalize_layout contract.
_LEFT_MARGIN = 0.08
_RIGHT_MARGIN = 0.95
_BOTTOM_MARGIN = 0.1


def _subplots(
    n_rows: int,
    n_cols: int,
    *,
    figsize: Tuple[float, float],
    height_ratios: Optional[List[float]],
    width_ratios: Optional[List[float]] = None,
    sharex: bool = False,
    row_spacing: float,
) -> Tuple[go.Figure, List[_Panel]]:
    """Build the row-major panel handles and style their axes once."""
    # Leave at least half the paper for the panels on large figures.
    fig = make_subplots(
        rows=n_rows,
        cols=n_cols,
        shared_xaxes=sharex,
        column_widths=normalize_ratios(width_ratios),
        row_heights=normalize_ratios(height_ratios),
        horizontal_spacing=min(0.08, 0.5 / max(1, n_cols - 1)),
        vertical_spacing=min(row_spacing, 0.5 / max(1, n_rows - 1)),
    )
    width, height = pixels(figsize)
    fig.update_layout(
        width=width, height=height, showlegend=True, template="plotly_white"
    )
    panels = []
    for row in range(1, n_rows + 1):
        for col in range(1, n_cols + 1):
            panel = _Panel(fig, row, col, n_cols)
            fig.update_layout(
                **{panel.axis("xaxis"): _AXIS_STYLE, panel.axis("yaxis"): _AXIS_STYLE}
            )
            panels.append(panel)
    return fig, panels


def _xaxis_depth(axis: go.layout.XAxis) -> float:
    """Estimate the pixels an x axis's tick labels and title take below it.

    plotly.js measures the text in the browser and widens the margin to fit,
    so the margin a figure ends up with is not known here. The constants are
    fitted to the margins Chrome gives, on the generous side.
    """
    size = axis.tickfont.size or 12
    angle = math.radians(axis.tickangle or 0)
    labels = axis.ticktext if axis.ticktext is not None else ()
    longest = max(map(len, labels), default=0)
    ticks = size * (0.7 * longest * abs(math.sin(angle)) + 1.3 * math.cos(angle))
    return ticks + (axis.title.font.size + 20 if axis.title.text else 0)


def _legend_glyph(entry: LegendEntry) -> dict:
    """Scatter properties that draw one legend entry's swatch."""
    if entry.marker == "line":
        return dict(
            mode="lines",
            line=dict(
                color=entry.color,
                dash=_DASH_MAP.get(entry.linestyle, "dash"),
                width=entry.linewidth,
            ),
        )
    symbol = (
        "square"
        if entry.marker == "patch"
        else _MARKER_SYMBOLS.get(entry.marker, "circle")
    )
    return dict(
        mode="markers",
        marker=dict(
            symbol=symbol,
            size=10,
            color=entry.color,
            line=dict(color=entry.edgecolor or "black", width=0.5),
        ),
    )


@register_backend("plotly")
class PlotlyBackend:
    """Plotly backend for interactive plot generation.

    Produces interactive HTML plots with hover tooltips showing:
    - SNP RS ID
    - P-value
    - R² with lead SNP
    - Nearest gene
    """

    def create_figure(
        self,
        height_ratios: List[float],
        figsize: Tuple[float, float],
        sharex: bool = True,
    ) -> Tuple[go.Figure, List[_Panel]]:
        """Create a figure with one panel per height ratio."""
        return _subplots(
            len(height_ratios),
            1,
            figsize=figsize,
            height_ratios=height_ratios,
            sharex=sharex,
            row_spacing=0.02,
        )

    def create_figure_grid(
        self,
        n_rows: int,
        n_cols: int,
        width_ratios: Optional[List[float]] = None,
        height_ratios: Optional[List[float]] = None,
        figsize: Tuple[float, float] = (12.0, 8.0),
    ) -> Tuple[go.Figure, List[_Panel]]:
        """Create a figure with a grid of subplots."""
        return _subplots(
            n_rows,
            n_cols,
            figsize=figsize,
            height_ratios=height_ratios,
            width_ratios=width_ratios,
            row_spacing=0.08,
        )

    def scatter(
        self,
        ax: _Panel,
        x: pd.Series,
        y: pd.Series,
        colors: Union[str, List[str], pd.Series],
        sizes: Union[float, List[float], pd.Series] = 60,
        marker: str = "o",
        edgecolor: str = "black",
        linewidth: float = 0.5,
        zorder: int = 2,
        hover_data: Optional[HoverData] = None,
        alpha: Optional[float] = None,
    ) -> None:
        """Create a scatter plot on the given panel."""
        fig, row, col = ax.fig, ax.row, ax.col

        # Convert matplotlib marker to plotly symbol
        symbol = _MARKER_SYMBOLS.get(marker, "circle")

        size = marker_diameter(sizes)

        # Build hover template
        if hover_data is not None:
            customdata = hover_data.frame.values
            hovertemplate = plotly_hovertemplate(hover_data)
        else:
            customdata = None
            hovertemplate = "x: %{x}<br>y: %{y:.2f}<extra></extra>"

        marker: dict[str, Any] = dict(
            color=marker_colors(colors),
            size=size,
            symbol=symbol,
            line=dict(color=edgecolor, width=linewidth),
        )
        if alpha is not None:
            marker["opacity"] = alpha

        trace = go.Scatter(
            x=x,
            y=y,
            mode="markers",
            marker=marker,
            customdata=customdata,
            hovertemplate=hovertemplate,
            name="",
            showlegend=False,
        )

        fig.add_trace(trace, row=row, col=col)

    def line(
        self,
        ax: Union[_Panel, _SecondaryAxis],
        x: pd.Series,
        y: pd.Series,
        color: str = "blue",
        linewidth: float = 1.5,
        alpha: float = 1.0,
        linestyle: str = "-",
        zorder: int = 1,
    ) -> None:
        """Create a line plot on the given panel or secondary axis."""
        dash = _DASH_MAP.get(linestyle, "solid")
        # A secondary trace decorates the panel's data, so it skips the hover.
        hoverinfo = "skip" if isinstance(ax, _SecondaryAxis) else None

        trace = go.Scatter(
            x=x,
            y=y,
            mode="lines",
            line=dict(color=color, width=linewidth, dash=dash),
            opacity=alpha,
            name="",
            showlegend=False,
            xaxis=ax.xref,
            yaxis=ax.yref,
            hoverinfo=hoverinfo,
        )

        ax.fig.add_trace(trace)

    def fill_between(
        self,
        ax: Union[_Panel, _SecondaryAxis],
        x: pd.Series,
        y1: Union[float, pd.Series],
        y2: Union[float, pd.Series],
        color: str = "blue",
        alpha: float = 0.3,
        zorder: int = 0,
    ) -> None:
        """Fill area between two y-values."""
        y1 = pd.Series(broadcast(y1, len(x)))
        y2 = pd.Series(broadcast(y2, len(x)))

        trace = go.Scatter(
            x=pd.concat([x, x[::-1]]),
            y=pd.concat([y2, y1[::-1]]),
            fill="toself",
            fillcolor=color,
            opacity=alpha,
            line=dict(width=0),
            showlegend=False,
            hoverinfo="skip",
            xaxis=ax.xref,
            yaxis=ax.yref,
        )

        ax.fig.add_trace(trace)

    def axhline(
        self,
        ax: _Panel,
        y: float,
        color: str = "grey",
        linestyle: str = "--",
        linewidth: float = 1.0,
        alpha: float = 1.0,
        zorder: int = 1,
    ) -> None:
        """Add a horizontal line across the panel."""
        fig, row, col = ax.fig, ax.row, ax.col
        dash = _DASH_MAP.get(linestyle, "dash")

        fig.add_hline(
            y=y,
            line_dash=dash,
            line_color=color,
            line_width=linewidth,
            opacity=alpha,
            row=row,
            col=col,
            exclude_empty_subplots=False,
        )

    def add_text(
        self,
        ax: _Panel,
        x: float,
        y: float,
        text: str,
        fontsize: int = 10,
        ha: str = "center",
        va: str = "bottom",
        color: str = "black",
    ) -> None:
        """Add text annotation to panel."""
        fig, row, col = ax.fig, ax.row, ax.col

        # Map alignment
        xanchor_map = {"center": "center", "left": "left", "right": "right"}
        yanchor_map = {"bottom": "bottom", "top": "top", "center": "middle"}

        fig.add_annotation(
            x=x,
            y=y,
            text=html.escape(str(text), quote=False),
            font=dict(size=fontsize, color=color),
            xanchor=xanchor_map.get(ha, "center"),
            yanchor=yanchor_map.get(va, "bottom"),
            showarrow=False,
            row=row,
            col=col,
        )

    def add_rectangle(
        self,
        ax: _Panel,
        xy: Tuple[float, float],
        width: float,
        height: float,
        facecolor: Optional[str] = "blue",
        edgecolor: str = "black",
        linewidth: float = 0.5,
        zorder: int = 2,
    ) -> None:
        """Add a rectangle to the panel."""
        fig, row, col = ax.fig, ax.row, ax.col

        x0, y0 = xy
        x1, y1 = x0 + width, y0 + height

        fig.add_shape(
            type="rect",
            x0=x0,
            y0=y0,
            x1=x1,
            y1=y1,
            fillcolor=facecolor or "rgba(0,0,0,0)",
            line=dict(color=edgecolor, width=linewidth),
            row=row,
            col=col,
        )

    def add_polygon(
        self,
        ax: _Panel,
        points: List[List[float]],
        facecolor: str = "blue",
        edgecolor: str = "black",
        linewidth: float = 0.5,
        zorder: int = 2,
    ) -> None:
        """Add a polygon (e.g., triangle for strand arrows) to the panel."""
        fig, row, col = ax.fig, ax.row, ax.col

        # Build SVG path from points
        path = f"M {points[0][0]} {points[0][1]}"
        for px, py in points[1:]:
            path += f" L {px} {py}"
        path += " Z"

        fig.add_shape(
            type="path",
            path=path,
            fillcolor=facecolor,
            line=dict(color=edgecolor, width=linewidth),
            row=row,
            col=col,
        )

    def set_xlim(self, ax: _Panel, left: float, right: float) -> None:
        """Set x-axis limits."""
        ax.fig.update_layout(**{ax.axis("xaxis"): dict(range=[left, right])})

    def set_ylim(self, ax: _Panel, bottom: float, top: float) -> None:
        """Set y-axis limits."""
        ax.fig.update_layout(**{ax.axis("yaxis"): dict(range=[bottom, top])})

    def set_xlabel(self, ax: _Panel, label: str, fontsize: int = 12) -> None:
        """Set x-axis label."""
        label = convert_latex_to_unicode(label)
        ax.fig.update_layout(
            **{ax.axis("xaxis"): dict(title=dict(text=label, font=dict(size=fontsize)))}
        )

    def set_ylabel(self, ax: _Panel, label: str, fontsize: int = 12) -> None:
        """Set y-axis label."""
        label = convert_latex_to_unicode(label)
        ax.fig.update_layout(
            **{ax.axis("yaxis"): dict(title=dict(text=label, font=dict(size=fontsize)))}
        )

    def set_yticks(
        self,
        ax: _Panel,
        positions: Sequence[float],
        labels: List[str],
        fontsize: int = 10,
    ) -> None:
        """Set y-axis tick positions and labels."""
        ax.fig.update_layout(
            **{
                ax.axis("yaxis"): dict(
                    tickmode="array",
                    tickvals=positions,
                    ticktext=labels,
                    tickfont=dict(size=fontsize),
                )
            }
        )

    def set_xticks(
        self,
        ax: _Panel,
        positions: Sequence[float],
        labels: List[str],
        fontsize: int = 10,
        rotation: int = 0,
        ha: str = "center",
    ) -> None:
        """Set x-axis tick positions and labels."""
        ax.fig.update_layout(
            **{
                ax.axis("xaxis"): dict(
                    tickmode="array",
                    tickvals=positions,
                    ticktext=labels,
                    tickfont=dict(size=fontsize),
                    tickangle=-rotation if rotation else 0,
                )
            }
        )

    def set_tick_fontsize(self, ax: _Panel, fontsize: int) -> None:
        """Set the tick label size on both axes."""
        ax.fig.update_layout(
            **{
                ax.axis(axis): dict(tickfont=dict(size=fontsize))
                for axis in ("xaxis", "yaxis")
            }
        )

    def set_title(
        self,
        ax: _Panel,
        title: str,
        fontsize: int = 14,
        fontweight: Literal["bold", "normal"] = "bold",
    ) -> None:
        """Title a panel with an annotation just above its own plotting area.

        The layout title is the figure's, which ``set_suptitle`` writes, so a
        panel title never uses it, whatever the panel's position.
        """
        escaped = html.escape(title, quote=False)
        ax.fig.add_annotation(
            text=f"<b>{escaped}</b>" if fontweight == "bold" else escaped,
            xref=f"{ax.ref('x')} domain",
            yref=f"{ax.ref('y')} domain",
            x=0.5,
            y=1.0,
            yshift=4,
            showarrow=False,
            font=dict(size=fontsize),
            xanchor="center",
            yanchor="bottom",
        )

    def set_suptitle(
        self,
        fig: go.Figure,
        title: str,
        fontsize: int = 14,
        fontweight: Literal["bold", "normal"] = "bold",
    ) -> None:
        """Set the figure title, using bold markup when requested."""
        escaped = html.escape(title, quote=False)
        fig.update_layout(
            title=dict(
                text=f"<b>{escaped}</b>" if fontweight == "bold" else escaped,
                font=dict(size=fontsize),
                x=0.5,
                xanchor="center",
            )
        )

    def set_footer(self, fig: go.Figure, text: str, fontsize: int = 10) -> None:
        """Grow the bottom margin by one text line and write the footer in it."""
        labels = max(_xaxis_depth(axis) for axis in fig.select_xaxes())
        bottom = max(fig.layout.margin.b, math.ceil(labels)) + 2 * fontsize
        fig.update_layout(margin=dict(b=bottom))
        fig.add_annotation(
            text=f"<i>{html.escape(text, quote=False)}</i>",
            xref="paper",
            yref="paper",
            x=0.5,
            y=0,
            xanchor="center",
            yanchor="bottom",
            yshift=-bottom,
            showarrow=False,
            font=dict(size=fontsize, color=FOOTER_COLOR),
        )

    def create_twin_axis(self, ax: _Panel) -> _SecondaryAxis:
        """Create a secondary y-axis and return its handle.

        Raises:
            ValidationError: If the secondary axis name is a subplot's own
                y-axis, which happens from 100 subplots up.
        """
        secondary_y = ax.secondary_ref()
        key = secondary_axis_key(secondary_y)
        # A subplot's own y-axis overlays nothing; an earlier twin axis does.
        if key in ax.fig.layout and ax.fig.layout[key].overlaying is None:
            raise ValidationError(
                f"Cannot add a secondary y-axis to subplot {ax.subplot_idx}: "
                f"its name, {key}, is the y-axis of another subplot. "
                "Secondary axes need a figure of at most 99 subplots."
            )
        ax.fig.update_layout(
            **{
                key: dict(
                    overlaying=ax.ref("y"),
                    side="right",
                    anchor=ax.ref("x"),
                    showgrid=False,
                    showline=False,
                    zeroline=False,
                )
            }
        )

        return _SecondaryAxis(ax, secondary_y)

    def set_secondary_ylim(
        self,
        secondary: _SecondaryAxis,
        bottom: float,
        top: float,
    ) -> None:
        """Set secondary y-axis limits."""
        secondary.fig.update_layout(
            **{secondary_axis_key(secondary.yref): dict(range=[bottom, top])}
        )

    def set_secondary_ylabel(
        self,
        secondary: _SecondaryAxis,
        label: str,
        color: str = "black",
        fontsize: int = 10,
    ) -> None:
        """Set secondary y-axis label."""
        label = convert_latex_to_unicode(label)
        secondary.fig.update_layout(
            **{
                secondary_axis_key(secondary.yref): dict(
                    title=dict(text=label, font=dict(size=fontsize, color=color)),
                    tickfont=dict(color=color),
                )
            }
        )

    def add_panel_label(
        self,
        ax: _Panel,
        label: str,
        x_frac: float = 0.02,
        y_frac: float = 0.95,
    ) -> None:
        """Add label text at fractional position in panel."""
        fig, row, col = ax.fig, ax.row, ax.col
        fig.add_annotation(
            text=f"<b>{html.escape(label, quote=False)}</b>",
            xref="x domain",
            yref="y domain",
            x=x_frac,
            y=y_frac,
            showarrow=False,
            font=dict(size=12),
            row=row,
            col=col,
        )

    def add_legend(
        self,
        ax: _Panel,
        entries: List[LegendEntry],
        title: Optional[str] = None,
        location: Literal["upper right", "lower right"] = "upper right",
        horizontal: bool = False,
    ) -> None:
        """Render legend entries as an independently-positioned Plotly legend.

        Each call allocates a fresh legend key (legend, legend2, ...) so several
        legends coexist on one figure, positioned per panel row.
        """
        fig = ax.fig
        legend_key = next_legend_key(fig.layout)
        for entry in entries:
            fig.add_trace(
                go.Scatter(
                    x=[None],
                    y=[None],
                    name=entry.label,
                    showlegend=True,
                    legend=legend_key,
                    **_legend_glyph(entry),
                ),
                row=ax.row,
                col=ax.col,
            )
        configure_legend(
            ax,
            legend_key,
            convert_latex_to_unicode(title or ""),
            location=location,
            horizontal=horizontal,
        )

    def hide_yaxis(self, ax: _Panel) -> None:
        """Hide y-axis ticks, labels, line, and grid for gene track panels."""
        ax.fig.update_layout(
            **{
                ax.axis("yaxis"): dict(
                    showticklabels=False,
                    showline=False,
                    showgrid=False,
                    ticks="",
                )
            }
        )

    def format_xaxis_mb(self, ax: _Panel) -> None:
        """Format x-axis to show megabase values."""
        xaxis_name = ax.axis("xaxis")
        panel_range = x_range(ax, xaxis_name)
        if not panel_range:
            return
        tickvals, ticktext = mb_tick_positions(panel_range[0], panel_range[1])
        ax.fig.update_layout(
            **{
                xaxis_name: dict(
                    tickvals=tickvals,
                    ticktext=ticktext,
                    ticksuffix=" Mb",
                )
            }
        )

    def axvline(
        self,
        ax: _Panel,
        x: float,
        color: str = "grey",
        linestyle: str = "--",
        linewidth: float = 1.0,
        alpha: float = 1.0,
        zorder: int = 1,
    ) -> None:
        """Add a vertical line across the panel."""
        fig, row, col = ax.fig, ax.row, ax.col
        dash = _DASH_MAP.get(linestyle, "dash")

        fig.add_vline(
            x=x,
            line_dash=dash,
            line_color=color,
            line_width=linewidth,
            opacity=alpha,
            row=row,
            col=col,
            exclude_empty_subplots=False,
        )

    def errorbar_h(
        self,
        ax: _Panel,
        x: pd.Series,
        y: pd.Series,
        xerr_lower: pd.Series,
        xerr_upper: pd.Series,
        color: str = "black",
        linewidth: float = 1.5,
        capsize: float = 3,
        zorder: int = 3,
    ) -> None:
        """Add horizontal error bars."""
        fig, row, col = ax.fig, ax.row, ax.col

        trace = go.Scatter(
            x=x,
            y=y,
            mode="markers",
            marker=dict(size=0),
            error_x=dict(
                type="data",
                symmetric=False,
                array=xerr_upper,
                arrayminus=xerr_lower,
                color=color,
                thickness=linewidth,
                width=capsize,
            ),
            showlegend=False,
        )

        fig.add_trace(trace, row=row, col=col)

    def finalize_layout(
        self,
        fig: go.Figure,
        top: float = 0.95,
        hspace: Optional[float] = 0.08,
    ) -> None:
        """Adjust layout margins.

        ``hspace`` is ignored: panel spacing is fixed when the subplots are
        created.
        """
        width, height = fig.layout.width, fig.layout.height
        fig.update_layout(
            margin=dict(
                l=int(_LEFT_MARGIN * width) if width else 80,
                r=int((1 - _RIGHT_MARGIN) * width) if width else 50,
                t=int((1 - top) * height) if height else 50,
                b=int(_BOTTOM_MARGIN * height) if height else 80,
            )
        )

    def add_region_highlight(
        self,
        axes: List[_Panel],
        x_start: float,
        x_end: float,
        color: str = "yellow",
        alpha: float = 0.3,
    ) -> None:
        """Highlight an x-range on each of the given subplots."""
        for ax in axes:
            ax.fig.add_vrect(
                x0=x_start,
                x1=x_end,
                fillcolor=color,
                opacity=alpha,
                layer="below",
                line_width=0,
                row=ax.row,
                col=ax.col,
                exclude_empty_subplots=False,
            )

    def add_heatmap(
        self,
        ax: _Panel,
        data: Any,
        x_coords: Sequence[float],
        y_coords: Sequence[float],
        cmap_colors: List[str],
        vmin: float = 0.0,
        vmax: float = 1.0,
        colorbar_label: Optional[str] = None,
    ) -> None:
        """Render a heatmap of an already-shaped matrix.

        Plotly draws the colour scale as part of the heatmap trace, so the
        label turns the trace's own scale on.
        """
        import numpy as np

        fig, row, col = ax.fig, ax.row, ax.col

        values = np.ma.asarray(data, dtype=float)
        mask = np.ma.getmaskarray(values)
        nan = np.isnan(values.data)
        # numpy's stubs reject None; the object array it gives is the point.
        z = np.where(mask | nan, None, values.data)  # ty: ignore[no-matching-overload]

        colorscale = [[0, cmap_colors[0]], [1, cmap_colors[1]]]

        fig.add_trace(
            go.Heatmap(
                z=z.tolist(),
                x=list(x_coords),
                y=list(y_coords),
                colorscale=colorscale,
                zmin=vmin,
                zmax=vmax,
                hoverongaps=False,
                showscale=colorbar_label is not None,
                colorbar=None if colorbar_label is None else dict(title=colorbar_label),
            ),
            row=row,
            col=col,
        )
        missing = nan & ~mask
        if missing.any():
            fig.add_trace(
                go.Heatmap(
                    z=np.where(missing, 1, None).tolist(),  # ty: ignore[no-matching-overload]
                    x=x_coords,
                    y=y_coords,
                    colorscale=[[0, LD_NA_COLOR], [1, LD_NA_COLOR]],
                    zmin=0,
                    zmax=1,
                    showscale=False,
                    hoverongaps=False,
                    hovertemplate="LD: NA<extra></extra>",
                ),
                row=row,
                col=col,
            )
