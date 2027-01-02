"""Bokeh backend for pyLocusZoom.

Interactive backend with hover tooltips, well-suited for dashboards.
"""

import html
import math
from typing import (
    Any,
    List,
    Literal,
    NamedTuple,
    Optional,
    Sequence,
    Tuple,
    Union,
    cast,
)

import numpy as np
import pandas as pd
from bokeh.layouts import column, row
from bokeh.models import (
    BasicTicker,
    BoxAnnotation,
    ColorBar,
    ColumnDataSource,
    CustomJSTickFormatter,
    DataRange1d,
    Div,
    HoverTool,
    Label,
    Legend,
    LegendItem,
    LinearAxis,
    LinearColorMapper,
    Range1d,
    Span,
    TeeHead,
    Title,
    Whisker,
)
from bokeh.plotting import figure
from matplotlib.colors import LinearSegmentedColormap, to_hex

from ..colors import FOOTER_COLOR, LD_NA_COLOR
from . import convert_latex_to_unicode, register_backend
from ._coerce import (
    broadcast,
    marker_colors,
    marker_diameter,
    per_point,
    pixels,
    split_pixels,
)
from .composition import LegendEntry, cell_edges
from .hover import HoverData, bokeh_tooltips

# Style mappings (matplotlib -> Bokeh)
_MARKER_MAP = {
    "o": "circle",
    "D": "diamond",
    "s": "square",
    "^": "triangle",
    "v": "inverted_triangle",
}
_DASH_MAP = {
    "-": "solid",
    "--": "dashed",
    ":": "dotted",
    "-.": "dashdot",
}
# matplotlib va vocabulary to bokeh text_baseline; "top" and "bottom" pass through.
_BASELINE_MAP = {"center": "middle", "baseline": "alphabetic"}
# Namespaces hover columns in a ColumnDataSource so a hover column named "x"
# or "size" cannot shadow the keys scatter() sets for geometry and styling.
_HOVER_KEY_PREFIX = "hover_"
_DEFAULT_RANGE = "default"
_SECONDARY_RANGE = "secondary"


class _SecondaryAxis(NamedTuple):
    """A figure's secondary y-axis, as returned by ``create_twin_axis``."""

    figure: figure
    axis: LinearAxis
    y_range: Range1d
    name: str = _SECONDARY_RANGE


def _style_panel(p: figure) -> None:
    """Give a panel the clean LocusZoom look: no grid, black axes, no minor ticks."""
    p.grid.visible = False
    p.outline_line_color = None
    p.xaxis.axis_line_color = "black"
    p.yaxis.axis_line_color = "black"
    p.xaxis.minor_tick_line_color = None
    p.yaxis.minor_tick_line_color = None


def _draw_target(ax: Union[figure, _SecondaryAxis]) -> Tuple[figure, str]:
    """The figure to draw on and the y-range to draw against."""
    if isinstance(ax, _SecondaryAxis):
        return ax.figure, ax.name
    return ax, _DEFAULT_RANGE


def _legend_renderer(ax: figure, entry: LegendEntry, proxy: dict) -> Any:
    """Draw the glyph for one legend entry's swatch on the proxy data."""
    if entry.marker == "line":
        return ax.line(
            line_color=entry.color,
            line_dash=_DASH_MAP.get(entry.linestyle, "dashed"),
            line_width=entry.linewidth,
            **proxy,
        )
    marker = (
        "square" if entry.marker == "patch" else _MARKER_MAP.get(entry.marker, "circle")
    )
    return ax.scatter(
        marker=marker,
        size=14,
        fill_color=entry.color,
        line_color=entry.edgecolor or "black",
        line_width=0.5,
        **proxy,
    )


@register_backend("bokeh")
class BokehBackend:
    """Bokeh backend for interactive plot generation.

    Produces interactive HTML plots suitable for embedding in web
    applications and dashboards.
    """

    def create_figure(
        self,
        height_ratios: List[float],
        figsize: Tuple[float, float],
        sharex: bool = True,
    ) -> Tuple[Any, List[figure]]:
        """Create a layout with one panel per height ratio."""
        width_px, total_height = pixels(figsize)
        heights = split_pixels(total_height, height_ratios, len(height_ratios))

        figures = []
        x_range = DataRange1d() if sharex else None

        for i, h in enumerate(heights):
            p = figure(
                width=width_px,
                height=h,
                x_range=x_range if x_range is not None else DataRange1d(),
                tools="pan,wheel_zoom,box_zoom,reset,save",
                toolbar_location="above" if i == 0 else None,
            )
            _style_panel(p)

            figures.append(p)

        # Create column layout (use default sizing mode to avoid validation warnings)
        layout = column(*figures)

        return layout, figures

    def create_figure_grid(
        self,
        n_rows: int,
        n_cols: int,
        width_ratios: Optional[List[float]] = None,
        height_ratios: Optional[List[float]] = None,
        figsize: Tuple[float, float] = (12.0, 8.0),
    ) -> Tuple[Any, List[figure]]:
        """Create a layout with a grid of subplots."""
        width_px, height_px = pixels(figsize)
        widths = split_pixels(width_px, width_ratios, n_cols)
        heights = split_pixels(height_px, height_ratios, n_rows)

        figures = []
        rows = []

        for i in range(n_rows):
            row_figures = []
            for j in range(n_cols):
                p = figure(
                    width=widths[j],
                    height=heights[i],
                    tools="pan,wheel_zoom,box_zoom,reset,save",
                    toolbar_location="above" if i == 0 and j == 0 else None,
                )
                _style_panel(p)

                row_figures.append(p)
                figures.append(p)

            rows.append(row(*row_figures))

        layout = column(*rows)

        return layout, figures

    def scatter(
        self,
        ax: figure,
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
        """Create a scatter plot on the given figure."""
        # Prepare data source
        data = {"x": x.values, "y": y.values}

        data["color"] = per_point(marker_colors(colors), len(x))
        data["size"] = per_point(marker_diameter(sizes), len(x))

        # Add hover data with namespaced keys to avoid collisions
        # with internal keys (x, y, color, size)
        tooltips = []
        if hover_data is not None:
            for col in hover_data.frame.columns:
                data[f"{_HOVER_KEY_PREFIX}{col}"] = hover_data.frame[col].values
            tooltips = bokeh_tooltips(hover_data, key_prefix=_HOVER_KEY_PREFIX)

        source = ColumnDataSource(data)

        marker_type = _MARKER_MAP.get(marker, "circle")
        alpha_kwargs: dict[str, Any] = (
            {} if alpha is None else {"fill_alpha": alpha, "line_alpha": alpha}
        )

        # Create scatter using scatter() method (Bokeh 3.4+ preferred API)
        renderer = ax.scatter(
            "x",
            "y",
            source=source,
            marker=marker_type,
            size="size",
            fill_color="color",
            line_color=edgecolor,
            line_width=linewidth,
            **alpha_kwargs,
        )

        # Add hover tool if we have hover data
        if tooltips:
            hover = HoverTool(
                tooltips=tooltips,
                renderers=[renderer],
                mode="mouse",
            )
            ax.add_tools(hover)

    def line(
        self,
        ax: Union[figure, _SecondaryAxis],
        x: pd.Series,
        y: pd.Series,
        color: str = "blue",
        linewidth: float = 1.5,
        alpha: float = 1.0,
        linestyle: str = "-",
        zorder: int = 1,
    ) -> None:
        """Create a line plot on the given figure or secondary axis."""
        target, y_range_name = _draw_target(ax)

        target.line(
            x.values,
            y.values,
            line_color=color,
            line_width=linewidth,
            line_alpha=alpha,
            line_dash=_DASH_MAP.get(linestyle, "solid"),
            y_range_name=y_range_name,
        )

    def fill_between(
        self,
        ax: Union[figure, _SecondaryAxis],
        x: pd.Series,
        y1: Union[float, pd.Series],
        y2: Union[float, pd.Series],
        color: str = "blue",
        alpha: float = 0.3,
        zorder: int = 0,
    ) -> None:
        """Fill area between two y-values."""
        target, y_range_name = _draw_target(ax)
        x_arr = x.values
        target.varea(
            x=x_arr,
            y1=broadcast(y1, len(x_arr)),
            y2=broadcast(y2, len(x_arr)),
            fill_color=color,
            fill_alpha=alpha,
            y_range_name=y_range_name,
        )

    def axhline(
        self,
        ax: figure,
        y: float,
        color: str = "grey",
        linestyle: str = "--",
        linewidth: float = 1.0,
        alpha: float = 1.0,
        zorder: int = 1,
    ) -> None:
        """Add a horizontal line across the figure."""
        line_dash = _DASH_MAP.get(linestyle, "dashed")

        span = Span(
            location=y,
            dimension="width",
            line_color=color,
            line_dash=line_dash,
            line_width=linewidth,
            line_alpha=alpha,
        )
        ax.add_layout(span)

    def add_text(
        self,
        ax: figure,
        x: float,
        y: float,
        text: str,
        fontsize: int = 10,
        ha: str = "center",
        va: str = "bottom",
        color: str = "black",
    ) -> None:
        """Add text annotation to figure."""
        label = Label(
            x=x,
            y=y,
            text=text,
            text_font_size=f"{fontsize}pt",
            text_color=color,
            # PlotBackend takes matplotlib's alignment strings; Bokeh validates them.
            text_align=ha,  # ty: ignore[invalid-argument-type]
            text_baseline=_BASELINE_MAP.get(va, va),  # ty: ignore[invalid-argument-type]
        )
        ax.add_layout(label)

    def add_rectangle(
        self,
        ax: figure,
        xy: Tuple[float, float],
        width: float,
        height: float,
        facecolor: Optional[str] = "blue",
        edgecolor: str = "black",
        linewidth: float = 0.5,
        zorder: int = 2,
    ) -> None:
        """Add a rectangle to the figure."""
        x_center = xy[0] + width / 2
        y_center = xy[1] + height / 2

        ax.rect(
            x=[x_center],
            y=[y_center],
            width=[width],
            height=[height],
            fill_color=facecolor,
            line_color=edgecolor,
            line_width=linewidth,
        )

    def add_polygon(
        self,
        ax: figure,
        points: List[List[float]],
        facecolor: str = "blue",
        edgecolor: str = "black",
        linewidth: float = 0.5,
        zorder: int = 2,
    ) -> None:
        """Add a polygon (e.g., triangle for strand arrows) to the figure."""
        xs = [p[0] for p in points]
        ys = [p[1] for p in points]

        # Bokeh patch() uses x/y (singular) for single polygon
        ax.patch(
            x=xs,
            y=ys,
            fill_color=facecolor,
            line_color=edgecolor,
            line_width=linewidth,
        )

    def set_xlim(self, ax: figure, left: float, right: float) -> None:
        """Set x-axis limits."""
        ax.x_range.update(start=left, end=right)

    def set_ylim(self, ax: figure, bottom: float, top: float) -> None:
        """Set y-axis limits."""
        ax.y_range.update(start=bottom, end=top)

    def set_xlabel(self, ax: figure, label: str, fontsize: int = 12) -> None:
        """Set x-axis label."""
        label = convert_latex_to_unicode(label)
        ax.xaxis.axis_label = label
        ax.xaxis.axis_label_text_font_size = f"{fontsize}pt"

    def set_ylabel(self, ax: figure, label: str, fontsize: int = 12) -> None:
        """Set y-axis label."""
        label = convert_latex_to_unicode(label)
        ax.yaxis.axis_label = label
        ax.yaxis.axis_label_text_font_size = f"{fontsize}pt"

    def set_yticks(
        self,
        ax: figure,
        positions: Sequence[float],
        labels: List[str],
        fontsize: int = 10,
    ) -> None:
        """Set y-axis tick positions and labels."""
        ax.yaxis.ticker = positions
        ax.yaxis.major_label_overrides = {
            pos: label for pos, label in zip(positions, labels)
        }
        ax.yaxis.major_label_text_font_size = f"{fontsize}pt"

    def set_xticks(
        self,
        ax: figure,
        positions: Sequence[float],
        labels: List[str],
        fontsize: int = 10,
        rotation: int = 0,
        ha: str = "center",
    ) -> None:
        """Set x-axis tick positions and labels."""
        ax.xaxis.ticker = positions
        ax.xaxis.major_label_overrides = {
            pos: label for pos, label in zip(positions, labels)
        }
        ax.xaxis.major_label_text_font_size = f"{fontsize}pt"
        if rotation:
            ax.xaxis.major_label_orientation = math.radians(rotation)

    def set_tick_fontsize(self, ax: figure, fontsize: int) -> None:
        """Set the tick label size on both axes."""
        for axis in (ax.xaxis, ax.yaxis):
            axis.major_label_text_font_size = f"{fontsize}pt"

    def set_title(
        self,
        ax: figure,
        title: str,
        fontsize: int = 14,
        fontweight: Literal["bold", "normal"] = "bold",
    ) -> None:
        """Set figure title."""
        cast(Title, ax.title).update(
            text=title, text_font_size=f"{fontsize}pt", text_font_style=fontweight
        )

    def set_suptitle(
        self,
        fig: Any,
        title: str,
        fontsize: int = 14,
        fontweight: Literal["bold", "normal"] = "bold",
    ) -> None:
        """Insert the title as the layout column's first row.

        It gets its own row, as the footer does, so the first panel keeps its
        own title.
        """
        fig.children.insert(
            0,
            Div(
                text=html.escape(title),
                styles={
                    "font-size": f"{fontsize}pt",
                    "font-weight": fontweight,
                    "text-align": "center",
                    "width": "100%",
                },
                sizing_mode="stretch_width",
            ),
        )

    def set_footer(self, fig: Any, text: str, fontsize: int = 10) -> None:
        """Append the footer to the layout column as a centred line of text."""
        fig.children.append(
            Div(
                text=html.escape(text),
                styles={
                    "font-size": f"{fontsize}pt",
                    "font-style": "italic",
                    "color": FOOTER_COLOR,
                    "text-align": "center",
                    "width": "100%",
                },
                sizing_mode="stretch_width",
            )
        )

    def create_twin_axis(self, ax: figure) -> _SecondaryAxis:
        """Create a secondary y-axis and return its handle."""
        # Add a second y-axis without tick marks (cleaner look)
        y_range = Range1d(start=0, end=100)
        ax.extra_y_ranges = {**ax.extra_y_ranges, _SECONDARY_RANGE: y_range}
        secondary_axis = LinearAxis(
            y_range_name=_SECONDARY_RANGE,
            major_tick_line_color=None,  # Hide major ticks
            minor_tick_line_color=None,  # Hide minor ticks
            major_label_text_font_size="0pt",  # Hide tick labels
        )
        ax.add_layout(secondary_axis, "right")

        return _SecondaryAxis(ax, secondary_axis, y_range)

    def set_secondary_ylim(
        self,
        secondary: _SecondaryAxis,
        bottom: float,
        top: float,
    ) -> None:
        """Set secondary y-axis limits."""
        secondary.y_range.start = bottom
        secondary.y_range.end = top

    def set_secondary_ylabel(
        self,
        secondary: _SecondaryAxis,
        label: str,
        color: str = "black",
        fontsize: int = 10,
    ) -> None:
        """Set secondary y-axis label."""
        secondary.axis.axis_label = convert_latex_to_unicode(label)
        secondary.axis.axis_label_text_font_size = f"{fontsize}pt"
        secondary.axis.axis_label_text_color = color
        secondary.axis.major_label_text_color = color

    def add_panel_label(
        self,
        ax: figure,
        label: str,
        x_frac: float = 0.02,
        y_frac: float = 0.95,
    ) -> None:
        """Add label text at fractional position in panel."""
        # Use screen coordinates so the label works regardless of whether
        # the data range has been resolved (DataRange1d starts as None)
        # create_figure and create_figure_grid always set both sizes.
        x_px = int(x_frac * cast(int, ax.width))
        y_px = int(y_frac * cast(int, ax.height))

        label_obj = Label(
            x=x_px,
            y=y_px,
            x_units="screen",
            y_units="screen",
            text=label,
            text_font_size="12px",
            text_font_style="bold",
        )
        ax.add_layout(label_obj)

    def _ensure_legend_range(self, ax: figure) -> Any:
        """Ensure legend range exists and return a dummy data source.

        Creates a separate y-range for legend glyphs so they don't affect
        the main plot's axis scaling.
        """
        if "legend_range" not in ax.extra_y_ranges:
            ax.extra_y_ranges["legend_range"] = Range1d(start=0, end=1)
        return ColumnDataSource(data={"x": [0], "y": [0]})

    def _create_legend(
        self,
        ax: figure,
        items: List[Any],
        title: str,
        location: str = "upper right",
        horizontal: bool = False,
    ) -> None:
        """Create and add a styled legend to one of the figure's right corners."""
        legend = Legend(
            items=items,
            location="bottom_right" if location == "lower right" else "top_right",
            title=convert_latex_to_unicode(title),
            background_fill_alpha=0.9,
            border_line_color="black",
            spacing=0,
            # bokeh's stubs type Padding as a Property.
            padding=4,  # ty: ignore[invalid-argument-type]
            label_height=12,
            glyph_height=12,
        )
        if horizontal:
            legend.update(
                orientation="horizontal",
                background_fill_alpha=0,
                border_line_color=None,
                spacing=10,
                margin=2,
            )
        ax.add_layout(legend)

    def add_legend(
        self,
        ax: figure,
        entries: List[LegendEntry],
        title: Optional[str] = None,
        location: Literal["upper right", "lower right"] = "upper right",
        horizontal: bool = False,
    ) -> None:
        """Render legend entries as a Bokeh legend using invisible glyphs."""
        proxy = dict(
            x="x",
            y="y",
            source=self._ensure_legend_range(ax),
            y_range_name="legend_range",
            visible=False,
        )
        items = [
            LegendItem(
                label=entry.label, renderers=[_legend_renderer(ax, entry, proxy)]
            )
            for entry in entries
        ]
        self._create_legend(ax, items, title or "", location, horizontal)

    def hide_yaxis(self, ax: figure) -> None:
        """Hide y-axis ticks, labels, line, and grid for gene track panels."""
        ax.yaxis.visible = False
        ax.ygrid.visible = False

    def format_xaxis_mb(self, ax: figure) -> None:
        """Format x-axis to show megabase values."""
        ax.xaxis.ticker = BasicTicker(min_interval=1)
        ax.xaxis.formatter = CustomJSTickFormatter(
            code="""
                const step = ticks.length > 1 ? Math.abs(ticks[1] - ticks[0]) : 1;
                const precision = Math.max(2, Math.ceil(Math.log10(1e6 / Math.max(1, step))));
                return (tick / 1e6).toFixed(precision);
            """
        )

    def axvline(
        self,
        ax: figure,
        x: float,
        color: str = "grey",
        linestyle: str = "--",
        linewidth: float = 1.0,
        alpha: float = 1.0,
        zorder: int = 1,
    ) -> None:
        """Add a vertical line across the figure."""
        line_dash = _DASH_MAP.get(linestyle, "dashed")

        span = Span(
            location=x,
            dimension="height",
            line_color=color,
            line_dash=line_dash,
            line_width=linewidth,
            line_alpha=alpha,
        )
        ax.add_layout(span)

    def errorbar_h(
        self,
        ax: figure,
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
        # Calculate bounds
        lower = x - xerr_lower
        upper = x + xerr_upper

        source = ColumnDataSource(
            data={
                "y": y.values,
                "lower": lower.values,
                "upper": upper.values,
            }
        )

        # Bokeh measures a cap end to end; the contract measures half of it.
        cap = TeeHead(size=2 * capsize, line_color=color, line_width=linewidth)
        whisker = Whisker(
            source=source,
            base="y",
            lower="lower",
            upper="upper",
            dimension="width",
            line_color=color,
            line_width=linewidth,
            lower_head=cap,
            upper_head=cap,
        )
        ax.add_layout(whisker)

    def finalize_layout(
        self,
        fig: Any,
        top: float = 0.95,
        hspace: Optional[float] = 0.08,
    ) -> None:
        """Do nothing: a Bokeh column sizes and spaces its own panels."""

    def add_region_highlight(
        self,
        axes: List[figure],
        x_start: float,
        x_end: float,
        color: str = "yellow",
        alpha: float = 0.3,
    ) -> None:
        """Highlight an x-range across multiple Bokeh panels."""
        for ax in axes:
            ax.add_layout(
                BoxAnnotation(
                    left=x_start,
                    right=x_end,
                    fill_color=color,
                    fill_alpha=alpha,
                )
            )

    def add_heatmap(
        self,
        ax: figure,
        data: Any,
        x_coords: Sequence[float],
        y_coords: Sequence[float],
        cmap_colors: List[str],
        vmin: float = 0.0,
        vmax: float = 1.0,
        colorbar_label: Optional[str] = None,
    ) -> None:
        """Render a heatmap of an already-shaped matrix."""
        # Create custom palette from start to end color
        # For a simple 2-color gradient, create a palette of intermediate colors
        palette = _create_color_palette(cmap_colors[0], cmap_colors[1], 256)

        mapper = LinearColorMapper(
            palette=palette,
            low=vmin,
            high=vmax,
            nan_color=LD_NA_COLOR,
        )

        # A masked cell is one the caller shaped out, so no rect is emitted for
        # it. An unmasked NaN is missing data and still draws, in nan_color.
        masked = np.ma.getmaskarray(np.ma.asarray(data))
        n = data.shape[0]
        cells = [(i, j) for i in range(n) for j in range(n) if not masked[i, j]]
        x_edges, y_edges = cell_edges(x_coords), cell_edges(y_coords)
        xs = [sum(x_edges[j]) / 2 for _, j in cells]
        ys = [sum(y_edges[i]) / 2 for i, _ in cells]
        values = [float(data[i, j]) for i, j in cells]
        widths = [x_edges[j][1] - x_edges[j][0] for _, j in cells]
        heights = [y_edges[i][1] - y_edges[i][0] for i, _ in cells]

        source = ColumnDataSource(
            {"x": xs, "y": ys, "value": values, "w": widths, "h": heights}
        )

        ax.rect(
            x="x",
            y="y",
            width="w",
            height="h",
            fill_color={"field": "value", "transform": mapper},
            line_color=None,
            source=source,
        )
        if colorbar_label is not None:
            color_bar = ColorBar(
                color_mapper=mapper,
                ticker=BasicTicker(),
                label_standoff=6,
                title=colorbar_label,
            )
            ax.add_layout(color_bar, "right")


def _create_color_palette(start_color: str, end_color: str, n_colors: int) -> List[str]:
    """Create a linear color palette between two colors.

    Args:
        start_color: Starting color (hex or named CSS color).
        end_color: Ending color (hex or named CSS color).
        n_colors: Number of colors in palette.

    Returns:
        List of hex color strings.
    """
    cmap = LinearSegmentedColormap.from_list("ld", [start_color, end_color], N=n_colors)
    return [to_hex(cmap(i)) for i in range(n_colors)]
