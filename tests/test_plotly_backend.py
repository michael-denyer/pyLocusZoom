"""Tests for the Plotly backend's subplot addressing and titles."""

from unittest.mock import patch

import pandas as pd
import pytest
from plotly.subplots import make_subplots

from pylocuszoom.backends.composition import LegendEntry, mb_tick_positions
from pylocuszoom.backends.plotly_backend import PlotlyBackend
from pylocuszoom.backends.plotly_layout import _Panel
from pylocuszoom.exceptions import ValidationError
from pylocuszoom.manhattan_plotter import ManhattanPlotter


def test_tall_manhattan_stack_keeps_space_for_every_panel():
    frame = pd.DataFrame({"chr": [1], "pos": [100], "p_value": [0.1]})
    fig = ManhattanPlotter(backend="plotly").plot_manhattan_stacked(
        [frame] * 52, figsize=(12, 150), significance_threshold=None
    )
    domains = [
        fig.layout[trace.yaxis.replace("y", "yaxis")].domain for trace in fig.data
    ]
    assert len(domains) == 52
    assert all(low < high for low, high in domains)
    assert all(top[0] > bottom[1] for top, bottom in zip(domains, domains[1:]))
    assert sum(high - low for low, high in domains) == pytest.approx(0.5)


def test_legends_are_numbered_per_figure_without_serializing_traces():
    backend = PlotlyBackend()
    entry = LegendEntry(label="a", color="red", marker="o")
    for fig, axes in (
        backend.create_figure([1, 2], figsize=(6, 8)),
        backend.create_figure_grid(n_rows=2, n_cols=2),
    ):
        backend.scatter(axes[0], pd.Series([1]), pd.Series([2]), colors="blue")
        with patch.object(fig, "to_plotly_json", wraps=fig.to_plotly_json) as serialize:
            backend.add_legend(axes[-1], [entry], title="First")
            backend.add_legend(axes[-1], [entry], title="Second")
            serialize.assert_not_called()
        assert [trace.legend for trace in fig.data[1:]] == ["legend", "legend2"]
        assert fig.layout.legend.title.text == "First"
        assert fig.layout.legend2.title.text == "Second"
        assert (
            fig.layout.legend.y
            == fig.layout.legend2.y
            == fig.layout[axes[-1].axis("yaxis")].domain[1]
        )


class TestPlotlyGridSubplotAxisAddressing:
    """Plotly grid subplots are addressed by row and column.

    Axis helpers once used row-only axis names and several hard-coded col=1,
    so in create_figure_grid the QQ column received no axis limits or labels,
    QQ settings overwrote the Manhattan ones, and lines and shapes landed only
    in column 1.
    """

    def test_plotly_axis_name_accounts_for_column(self):
        """_axis_name should return different names for different columns in a grid."""
        backend = PlotlyBackend()
        fig, axes = backend.create_figure_grid(n_rows=1, n_cols=2, figsize=(12, 6))

        # In a 1x2 grid:
        # - (row=1, col=1) should use xaxis/yaxis (subplot index 1)
        # - (row=1, col=2) should use xaxis2/yaxis2 (subplot index 2)

        manhattan_ax = axes[0]  # (fig, row=1, col=1)
        qq_ax = axes[1]  # (fig, row=1, col=2)

        # Set different y-axis labels
        backend.set_ylabel(manhattan_ax, "Manhattan Y")
        backend.set_ylabel(qq_ax, "QQ Y")

        # Verify they are different axes - check layout has both yaxis and yaxis2
        # A row-only axis name would send both labels to yaxis
        layout = fig.layout

        # Check that we have distinct y-axis configurations
        yaxis_title = layout.yaxis.title.text if layout.yaxis.title else None
        yaxis2_title = (
            layout.yaxis2.title.text
            if hasattr(layout, "yaxis2") and layout.yaxis2 and layout.yaxis2.title
            else None
        )

        assert yaxis2_title is not None, (
            "yaxis2 should have a title set for column 2, but it's None. "
            "_axis_name ignores the column."
        )
        assert yaxis_title != yaxis2_title, (
            f"yaxis and yaxis2 have same title '{yaxis_title}'. "
            "Both columns write to the same axis."
        )

    @staticmethod
    def _qq_column_with_a_trace(backend):
        """A 1x2 grid whose column-2 panel holds a point.

        Plotly drops a row/col-addressed hline or vline on a subplot with no
        trace, so the column needs data before a line can land on it.
        """
        fig, axes = backend.create_figure_grid(n_rows=1, n_cols=2, figsize=(12, 6))
        backend.scatter(axes[1], pd.Series([1.0]), pd.Series([1.0]), colors="red")
        return fig, axes[1]

    def test_plotly_axhline_targets_correct_column(self):
        """axhline spans column 2's x domain at a y in column 2's data units."""
        backend = PlotlyBackend()
        fig, qq_ax = self._qq_column_with_a_trace(backend)

        backend.axhline(qq_ax, y=5.0, color="red")

        assert [(s.type, s.xref, s.yref, s.y0) for s in fig.layout.shapes] == [
            ("line", "x2 domain", "y2", 5.0)
        ]

    def test_plotly_add_rectangle_targets_correct_column(self):
        """add_rectangle should add shape to the correct column."""
        backend = PlotlyBackend()
        fig, axes = backend.create_figure_grid(n_rows=1, n_cols=2, figsize=(12, 6))

        backend.add_rectangle(axes[1], xy=(0, 0), width=1, height=1)

        assert [(s.type, s.xref, s.yref) for s in fig.layout.shapes] == [
            ("rect", "x2", "y2")
        ]

    def test_plotly_add_polygon_targets_correct_column(self):
        """add_polygon should add shape to the correct column."""
        backend = PlotlyBackend()
        fig, axes = backend.create_figure_grid(n_rows=1, n_cols=2, figsize=(12, 6))

        backend.add_polygon(axes[1], points=[[0, 0], [1, 0], [0.5, 1]])

        assert [(s.type, s.xref, s.yref) for s in fig.layout.shapes] == [
            ("path", "x2", "y2")
        ]

    def test_plotly_axvline_targets_correct_column(self):
        """axvline spans column 2's y domain at an x in column 2's data units."""
        backend = PlotlyBackend()
        fig, qq_ax = self._qq_column_with_a_trace(backend)

        backend.axvline(qq_ax, x=5.0, color="red")

        assert [(s.type, s.xref, s.yref, s.x0) for s in fig.layout.shapes] == [
            ("line", "x2", "y2 domain", 5.0)
        ]

    def test_plotly_set_xlim_targets_correct_column(self):
        """set_xlim should set limits on the correct column's x-axis."""
        backend = PlotlyBackend()
        fig, axes = backend.create_figure_grid(n_rows=1, n_cols=2, figsize=(12, 6))

        manhattan_ax = axes[0]  # (fig, row=1, col=1)
        qq_ax = axes[1]  # (fig, row=1, col=2)

        # Set different x-limits for each column
        backend.set_xlim(manhattan_ax, 0, 1000)
        backend.set_xlim(qq_ax, 0, 10)

        # Both columns should have different x-axis ranges
        layout = fig.layout

        xaxis_range = layout.xaxis.range if layout.xaxis.range else None
        xaxis2_range = (
            layout.xaxis2.range if hasattr(layout, "xaxis2") and layout.xaxis2 else None
        )

        assert xaxis2_range is not None, (
            "xaxis2 range should be set for column 2, but it's None"
        )
        assert xaxis_range != xaxis2_range, (
            "xaxis and xaxis2 have same range: both columns use the same axis."
        )

    def test_plot_manhattan_qq_distinct_axes(self, manhattan_rs_gwas_df):
        """plot_manhattan_qq should have distinct axis limits for Manhattan and QQ."""
        plotter = ManhattanPlotter(species="canine", backend="plotly")
        fig = plotter.plot_manhattan_qq(manhattan_rs_gwas_df)

        layout = fig.layout

        # Manhattan (column 1) x-axis should have large cumulative positions
        # QQ (column 2) x-axis should have small expected -log10(p) values

        # Check that both axes exist and have different ranges
        xaxis_range = layout.xaxis.range if layout.xaxis.range else None
        xaxis2_range = (
            layout.xaxis2.range
            if hasattr(layout, "xaxis2") and layout.xaxis2 and layout.xaxis2.range
            else None
        )

        assert xaxis_range is not None, "Manhattan x-axis should have range set"
        assert xaxis2_range is not None, "QQ plot x-axis (xaxis2) should have range set"

        # Manhattan range (in bp) should be much larger than QQ range (in -log10(p))
        manhattan_span = xaxis_range[1] - xaxis_range[0]
        qq_span = xaxis2_range[1] - xaxis2_range[0]

        # Manhattan positions are in millions, QQ is typically 0-10
        assert manhattan_span > 1000, (
            f"Manhattan x-range ({manhattan_span}) should be large (genomic positions)"
        )
        assert qq_span < 100, (
            f"QQ x-range ({qq_span}) should be small (-log10(p) values)"
        )

    @staticmethod
    def _grid_2x2():
        backend = PlotlyBackend()
        fig, axes = backend.create_figure_grid(n_rows=2, n_cols=2)
        for ax in axes:  # add_vrect skips subplots that hold no trace
            backend.scatter(ax, pd.Series([0.0, 30.0]), pd.Series([0.0, 1.0]), "blue")
        return backend, fig, axes

    def test_region_highlight_lands_on_the_panels_given(self):
        backend, fig, axes = self._grid_2x2()

        backend.add_region_highlight([axes[1], axes[3]], 10, 20)

        assert [(s.xref, s.yref) for s in fig.layout.shapes] == [
            ("x2", "y2 domain"),
            ("x4", "y4 domain"),
        ]

    def test_legend_lands_on_the_panel_given(self):
        backend, fig, axes = self._grid_2x2()

        backend.add_legend(axes[3], [LegendEntry(label="a", color="red", marker="o")])

        entry = fig.data[-1]
        assert (entry.xaxis, entry.yaxis) == ("x4", "y4")
        assert fig.layout.legend.y == fig.layout.yaxis4.domain[1]

    def test_legend_sits_in_the_column_of_the_panel_given(self):
        backend, fig, axes = self._grid_2x2()

        backend.add_legend(axes[2], [LegendEntry(label="a", color="red", marker="o")])

        left, right = fig.layout.xaxis3.domain
        assert left < fig.layout.legend.x < right
        assert fig.layout.legend.xanchor == "right"

    def test_fill_between_accepts_a_scalar_y2(self):
        backend = PlotlyBackend()
        fig, axes = backend.create_figure(height_ratios=[1.0], figsize=(6, 4))

        backend.fill_between(axes[0], pd.Series([1.0, 2.0]), pd.Series([3.0, 4.0]), 0.5)

        assert list(fig.data[-1].y) == [0.5, 0.5, 4.0, 3.0]


class TestPlotlySetTitleOverwriting:
    """Plotly set_title titles each grid subplot, not only the figure.

    It once updated only the figure title, so in plot_manhattan_qq the QQ title
    replaced the Manhattan one and in stacked mode only the first row got a QQ
    title.
    """

    def test_plotly_set_title_per_subplot(self):
        """set_title should set title for specific subplot using annotations for grids."""
        backend = PlotlyBackend()
        fig, axes = backend.create_figure_grid(n_rows=1, n_cols=2, figsize=(12, 6))

        manhattan_ax = axes[0]
        qq_ax = axes[1]

        # Set titles for each subplot
        backend.set_title(manhattan_ax, "Manhattan Plot")
        backend.set_title(qq_ax, "QQ Plot")

        # For grid layouts, titles are now added as annotations
        annotations = fig.layout.annotations
        assert annotations is not None and len(annotations) >= 2, (
            f"Expected at least 2 annotations for subplot titles, got {len(annotations) if annotations else 0}"
        )

        # Extract annotation texts
        annotation_texts = [ann.text for ann in annotations]

        # Both titles should appear (with potential HTML formatting)
        assert any("Manhattan" in str(t) for t in annotation_texts), (
            f"Manhattan title not found in annotations: {annotation_texts}"
        )
        assert any("QQ" in str(t) for t in annotation_texts), (
            f"QQ title not found in annotations: {annotation_texts}"
        )

    def test_plot_manhattan_qq_titles_only_the_qq_panel(self, manhattan_rs_gwas_df):
        """plot_manhattan_qq titles the QQ panel with lambda and leaves Manhattan bare."""
        plotter = ManhattanPlotter(species="canine", backend="plotly")
        fig = plotter.plot_manhattan_qq(manhattan_rs_gwas_df)

        texts = [a.text for a in fig.layout.annotations]
        assert len(texts) == 1
        assert texts[0].startswith("<b>λ = ")


class TestPlotlyTitleSlots:
    """A panel title and the figure title never share one layout slot."""

    def test_first_panel_title_survives_a_suptitle_on_one_column(self):
        backend = PlotlyBackend()
        fig, axes = backend.create_figure(height_ratios=[1.0, 1.0], figsize=(6, 6))

        backend.set_title(axes[0], "Panel")
        backend.set_suptitle(fig, "Figure")

        assert fig.layout.title.text == "<b>Figure</b>"
        assert [a.text for a in fig.layout.annotations] == ["<b>Panel</b>"]

    def test_a_panel_title_sits_above_its_own_panel(self):
        backend = PlotlyBackend()
        fig, axes = backend.create_figure(height_ratios=[1.0], figsize=(6, 6))

        backend.set_title(axes[0], "Panel", fontweight="normal")

        (title,) = fig.layout.annotations
        assert (title.text, title.xref, title.yref) == ("Panel", "x domain", "y domain")
        assert (title.y, title.yanchor) == (1.0, "bottom")


class TestPlotlyMegabaseTicksFollowTheAxisRange:
    """Tick ladders come from the axis limits, never from a panel's traces."""

    def test_each_panel_is_ticked_from_its_own_limits(self):
        backend = PlotlyBackend()
        fig, panels = backend.create_figure(
            height_ratios=[1.0, 1.0], figsize=(8, 6), sharex=False
        )
        backend.set_xlim(panels[0], 1_000_000, 2_000_000)
        backend.set_xlim(panels[1], 50_000_000, 51_000_000)

        backend.format_xaxis_mb(panels[0])
        backend.format_xaxis_mb(panels[1])

        assert (
            list(fig.layout.xaxis.tickvals)
            == mb_tick_positions(1_000_000, 2_000_000)[0]
        )
        assert (
            list(fig.layout.xaxis2.tickvals)
            == mb_tick_positions(50_000_000, 51_000_000)[0]
        )

    def test_shared_axis_panel_without_its_own_limits_is_ticked_from_the_shared_range(
        self,
    ):
        """A stacked panel whose traces are narrower than the region must still
        carry the region's tick ladder, taken from the axis it is matched to."""
        backend = PlotlyBackend()
        fig, panels = backend.create_figure(
            height_ratios=[1.0, 1.0], figsize=(8, 6), sharex=True
        )
        backend.set_xlim(panels[0], 1_000_000, 2_000_000)
        backend.scatter(
            panels[1], pd.Series([1_410_000, 1_660_000]), pd.Series([1.0, 2.0]), "blue"
        )

        backend.format_xaxis_mb(panels[0])
        backend.format_xaxis_mb(panels[1])

        expected = mb_tick_positions(1_000_000, 2_000_000)[0]
        assert list(fig.layout.xaxis.tickvals) == expected
        assert list(fig.layout.xaxis2.tickvals) == expected

    def test_panel_with_no_range_anywhere_is_left_to_plotly(self):
        backend = PlotlyBackend()
        fig, panels = backend.create_figure(height_ratios=[1.0], figsize=(8, 6))
        backend.scatter(
            panels[0], pd.Series([1_410_000, 1_660_000]), pd.Series([1.0, 2.0]), "blue"
        )

        backend.format_xaxis_mb(panels[0])

        assert fig.layout.xaxis.tickvals is None


class TestPlotlySecondaryAxisNeverTakesASubplotAxis:
    """A secondary axis is refused when its name belongs to a subplot.

    Secondary axes are named from ``y100`` up, and subplot 100's own y-axis is
    ``yaxis100``. Writing the secondary axis there turned subplot 100's axis
    into an overlay of subplot 1.
    """

    @pytest.mark.parametrize(("rows", "cols"), [(100, 1), (50, 2)])
    def test_the_hundredth_subplot_keeps_its_y_axis(self, rows, cols):
        """The limit is 99 subplots, whether they are rows or grid cells."""
        fig = make_subplots(rows=rows, cols=cols, vertical_spacing=0.005)
        before = fig.layout.yaxis100.to_plotly_json()

        with pytest.raises(ValidationError, match="yaxis100"):
            PlotlyBackend().create_twin_axis(_Panel(fig, 1, 1, cols))

        assert fig.layout.yaxis100.to_plotly_json() == before

    def test_ninety_nine_subplots_keep_the_y100_name(self):
        """Under the limit the first panel's secondary axis is still y100."""
        fig = make_subplots(rows=99, cols=1, vertical_spacing=0.005)

        secondary = PlotlyBackend().create_twin_axis(_Panel(fig, 1))

        assert secondary.yref == "y100"
        assert fig.layout.yaxis100.overlaying == "y"

    def test_a_panel_can_be_given_its_secondary_axis_twice(self):
        """A secondary axis the backend made earlier is not a subplot axis."""
        backend = PlotlyBackend()
        fig, panels = backend.create_figure(height_ratios=[1.0], figsize=(6, 4))
        backend.create_twin_axis(panels[0])

        assert backend.create_twin_axis(panels[0]).yref == "y100"

    def test_only_the_panels_whose_name_is_taken_are_refused(self):
        """In 130 subplots, panels 1 to 31 would take yaxis100 to yaxis130."""
        rows, cols = 26, 5
        fig = make_subplots(rows=rows, cols=cols, vertical_spacing=0.005)
        primary = {i: fig.layout[f"yaxis{i}"].to_plotly_json() for i in range(2, 131)}
        backend = PlotlyBackend()
        refused, yrefs = [], []
        for row in range(1, rows + 1):
            for col in range(1, cols + 1):
                panel = _Panel(fig, row, col, cols)
                try:
                    yrefs.append(backend.create_twin_axis(panel).yref)
                except ValidationError:
                    refused.append(panel.subplot_idx)

        assert refused == list(range(1, 32))
        assert yrefs == [f"y{i}" for i in range(131, 230)]
        assert {i: fig.layout[f"yaxis{i}"].to_plotly_json() for i in primary} == primary


@pytest.mark.parametrize(
    "weight, expected", [("bold", "<b>Study</b>"), ("normal", "Study")]
)
def test_figure_title_honors_font_weight(weight, expected):
    from pylocuszoom import GenomeWideStyle

    frame = pd.DataFrame({"chr": [1, 1], "pos": [100, 200], "p_value": [0.1, 0.01]})
    fig = ManhattanPlotter(species="human", backend="plotly").plot_manhattan_qq(
        frame, title="Study", style=GenomeWideStyle(title_fontweight=weight)
    )

    assert fig.layout.title.text == expected


class TestPlotlyHtmlEscaping:
    """User-supplied titles, panel labels, footers, and annotations are HTML-escaped."""

    def test_titles_and_labels_escape_html_without_escaping_quotes(self):
        backend = PlotlyBackend()
        fig, axes = backend.create_figure(height_ratios=[1.0], figsize=(6, 4))
        payload = "<img src=x onerror=\"alert(1)\"> & '<b>bold</b>'"
        escaped = (
            "&lt;img src=x onerror=\"alert(1)\"&gt; &amp; '&lt;b&gt;bold&lt;/b&gt;'"
        )

        backend.finalize_layout(fig)
        backend.set_title(axes[0], payload, fontweight="bold")
        backend.set_title(axes[0], payload, fontweight="normal")
        backend.set_suptitle(fig, payload, fontweight="bold")
        backend.add_panel_label(axes[0], payload)
        backend.add_text(axes[0], 0.5, 0.5, payload)
        backend.set_footer(fig, payload)

        assert fig.layout.title.text == f"<b>{escaped}</b>"
        assert "&quot;" not in fig.layout.title.text
        assert "&#x27;" not in fig.layout.title.text
        assert [a.text for a in fig.layout.annotations] == [
            f"<b>{escaped}</b>",
            escaped,
            f"<b>{escaped}</b>",
            escaped,
            f"<i>{escaped}</i>",
        ]

    def test_suptitle_normal_weight_escapes_html(self):
        backend = PlotlyBackend()
        fig, _ = backend.create_figure(height_ratios=[1.0], figsize=(6, 4))

        backend.set_suptitle(fig, "<script>alert(1)</script>", fontweight="normal")

        assert fig.layout.title.text == "&lt;script&gt;alert(1)&lt;/script&gt;"
