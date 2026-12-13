"""The regional LocusZoomPlotter: options, region selection and lead resolution."""

from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest

from pylocuszoom import (
    ColumnConfig,
    DisplayConfig,
    EqtlInput,
    LDConfig,
    LDHeatmapInput,
    LiftoverConfig,
    PanelInputs,
)
from pylocuszoom._liftover import InMemoryLifter
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.backends.composition import LD_LEGEND_TITLE
from pylocuszoom.colors import (
    LEAD_SNP_COLOR,
    LEAD_SNP_HIGHLIGHT_COLOR,
    NO_DATA_COLOR,
    get_ld_color,
)
from pylocuszoom.exceptions import ValidationError
from pylocuszoom.plotter import LocusZoomPlotter
from tests.figure_probes import PROBES

DISPLAY = DisplayConfig(show_recombination=False, snp_labels=False)


def _lead_marker_positions(fig, panel=0):
    """Return the x of every lead-SNP marker drawn on one panel."""
    return PROBES["matplotlib"].marker_x(fig, panel, color=LEAD_SNP_COLOR)


@pytest.mark.parametrize("backend", ["matplotlib", "plotly", "bokeh"])
def test_region_selects_points_and_scale_before_drawing(backend):
    frame = pd.DataFrame(
        {
            "chr": [2, 1, 1],
            "pos": [150, 150, 9_000_000],
            "p_value": [1e-8, 0.01, 1e-200],
            "rs": ["wrong", "wanted", "far"],
        }
    )
    original = frame.copy(deep=True)
    plotter = LocusZoomPlotter(species=None, backend=backend)
    fig = plotter.plot(
        frame,
        chrom=1,
        start=100,
        end=200,
        display=DISPLAY,
        significance_threshold=None,
    )
    probe = PROBES[backend]
    assert probe.marker_points(fig, color=NO_DATA_COLOR) == [(150, 2.0)]
    assert probe.y_range(fig)[1] == pytest.approx(2.3)
    pd.testing.assert_frame_equal(frame, original)


@pytest.mark.parametrize("pos_col", ["neglog10p", "ld_bin"])
def test_derived_columns_preserve_the_configured_position(pos_col):
    frame = pd.DataFrame(
        {"chr": 1, pos_col: [100, 200], "p_value": [0.1, 0.01], "ld": [0.2, 1.0]}
    )
    fig = LocusZoomPlotter(species=None).plot(
        frame,
        chrom=1,
        start=50,
        end=250,
        columns=ColumnConfig(pos_col=pos_col),
        ld=LDConfig(ld_col="ld"),
        display=DISPLAY,
    )
    points = set(PROBES["matplotlib"].marker_points(fig))
    assert points == {(100, 1), (200, 2)}


def test_computed_ld_does_not_overwrite_a_configured_position():
    frame = pd.DataFrame(
        {"chr": 1, "R2": [100, 200], "p_value": [0.1, 0.01], "rs": ["a", "b"]}
    )
    with patch("pylocuszoom._ld_enrichment.calculate_ld") as calculate:
        calculate.return_value = pd.DataFrame({"SNP": ["a", "b"], "R2": [1.0, 0.2]})
        fig = LocusZoomPlotter(species=None).plot(
            frame,
            chrom=1,
            start=50,
            end=250,
            columns=ColumnConfig(pos_col="R2"),
            ld=LDConfig(lead_pos=100, ld_reference_file="reference"),
            display=DISPLAY,
        )
    assert _lead_marker_positions(fig) == [100]


def test_lead_ranking_keeps_p_values_below_the_display_floor():
    frame = pd.DataFrame({"chr": 1, "pos": [100, 200], "p_value": [1e-301, 1e-310]})
    fig = LocusZoomPlotter(species=None).plot(
        frame, chrom=1, start=50, end=250, display=DISPLAY
    )
    assert PROBES["matplotlib"].marker_points(fig, color=LEAD_SNP_COLOR) == [
        (200, pytest.approx(300))
    ]


@pytest.mark.parametrize("backend", ["matplotlib", "plotly", "bokeh"])
def test_regional_scale_leaves_headroom_for_the_significance_line(backend):
    frame = pd.DataFrame({"chr": 1, "pos": [100, 200], "p_value": [0.1, 0.01]})
    fig = LocusZoomPlotter(species=None, backend=backend).plot(
        frame, chrom=1, start=50, end=250, display=DISPLAY, significance_threshold=1e-8
    )
    assert PROBES[backend].y_range(fig)[1] > 8


def test_ld_lead_comes_from_selected_chromosome():
    frame = pd.DataFrame(
        {
            "chr": [2, 1],
            "pos": [150, 150],
            "p_value": [1e-8, 0.01],
            "rs": ["wrong", "wanted"],
        }
    )
    leads = []

    def calculate(**kwargs):
        leads.append(kwargs["lead_snp"])
        return pd.DataFrame({"SNP": ["wanted"], "R2": [1.0]})

    with patch("pylocuszoom._ld_enrichment.calculate_ld", side_effect=calculate):
        LocusZoomPlotter(species=None).plot(
            frame,
            chrom=1,
            start=100,
            end=200,
            display=DISPLAY,
            ld=LDConfig(lead_pos=150, ld_reference_file="reference"),
        )
    assert leads == ["wanted"]


@pytest.mark.parametrize("override, expected", [(None, 150), ([175], 175)])
def test_stacked_resolves_shared_lead_and_per_panel_override(override, expected):
    frame = pd.DataFrame({"chr": 1, "pos": [150, 175], "p_value": [0.01, 1e-8]})
    fig = LocusZoomPlotter(species=None, backend="plotly").plot_stacked(
        [frame],
        chrom=1,
        start=100,
        end=200,
        display=DISPLAY,
        ld=LDConfig(lead_pos=150),
        lead_positions=override,
    )
    assert PROBES["plotly"].marker_x(fig, color=LEAD_SNP_COLOR) == [expected]


@pytest.mark.parametrize("lead", [0, -1])
def test_stacked_rejects_invalid_lead_positions(lead):
    frame = pd.DataFrame({"pos": [150], "p_value": [0.01]})
    with pytest.raises(ValueError, match="greater than or equal to 1"):
        LocusZoomPlotter(species=None).plot_stacked(
            [frame], chrom=1, start=100, end=200, display=DISPLAY, lead_positions=[lead]
        )


def test_duplicate_index_does_not_make_lead_ambiguous():
    frame = pd.DataFrame(
        {"chr": 1, "pos": [150, 175], "p_value": [0.01, 1e-8]}, index=[0, 0]
    )
    fig = LocusZoomPlotter(species=None, backend="plotly").plot(
        frame, chrom=1, start=100, end=200, display=DISPLAY, columns=ColumnConfig()
    )
    assert PROBES["plotly"].marker_x(fig, color=LEAD_SNP_COLOR) == [175]


@pytest.mark.parametrize("lead_positions", [[150]])
def test_duplicate_positions_use_one_strongest_lead_row(lead_positions):
    frame = pd.DataFrame(
        {
            "chr": [1, 1],
            "pos": [150, 150],
            "p_value": [0.1, 1e-8],
            "rs": ["weak", "strong"],
        }
    )
    observed_leads = []

    def calculate(**kwargs):
        observed_leads.append(kwargs["lead_snp"])
        return pd.DataFrame({"SNP": ["weak", "strong"], "R2": [0.2, 1.0]})

    with patch("pylocuszoom._ld_enrichment.calculate_ld", side_effect=calculate):
        fig = LocusZoomPlotter(species=None, backend="plotly").plot_stacked(
            [frame],
            chrom=1,
            start=100,
            end=200,
            display=DISPLAY,
            ld_reference_files=["reference"],
            lead_positions=lead_positions,
        )
    assert observed_leads == ["strong"]
    probe = PROBES["plotly"]
    assert probe.marker_points(fig, color=LEAD_SNP_COLOR) == [(150, 8.0)]
    assert "strong" in probe.hover_values(fig, color=LEAD_SNP_COLOR)


@pytest.mark.parametrize("stacked", [False, True])
def test_liftover_collision_keeps_the_lead_at_the_requested_source_position(stacked):
    frame = pd.DataFrame(
        {
            "chr": 1,
            "pos": [100, 100, 200],
            "p_value": [0.1, 0.01, 1e-8],
            "rs": ["weaker-sibling", "requested", "collision"],
        },
        index=[0, 0, 0],
    )
    plotter = LocusZoomPlotter(species=None, backend="plotly")
    options = {
        "chrom": 1,
        "start": 50,
        "end": 250,
        "display": DISPLAY,
        "ld": LDConfig(lead_pos=100, ld_reference_file="reference"),
        "liftover": LiftoverConfig(
            lifter=InMemoryLifter({("chr1", 99): 999, ("chr1", 199): 999})
        ),
    }
    with patch("pylocuszoom._ld_enrichment.calculate_ld") as calculate:
        calculate.return_value = pd.DataFrame({"SNP": ["requested"], "R2": [1.0]})
        fig = (
            plotter.plot_stacked([frame, frame], lead_positions=[100, 200], **options)
            if stacked
            else plotter.plot(frame, **options)
        )
    assert [call.kwargs["lead_snp"] for call in calculate.call_args_list] == (
        ["requested", "collision"] if stacked else ["requested"]
    )
    probe = PROBES["plotly"]
    leads = [
        probe.marker_points(fig, panel, color=LEAD_SNP_COLOR)
        for panel in range(probe.panel_count(fig))
    ]
    assert leads == ([[(1000, 2.0)], [(1000, 8.0)]] if stacked else [[(1000, 2.0)]])


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
def test_requested_lead_missing_from_region_warns(backend):
    frame = pd.DataFrame({"chr": 1, "pos": [150], "p_value": [0.1], "rs": ["other"]})
    with pytest.warns(
        UserWarning, match="LD colouring for panel 1 skipped.*175"
    ) as caught:
        fig = LocusZoomPlotter(species=None, backend=backend).plot(
            frame,
            chrom=1,
            start=100,
            end=200,
            display=DISPLAY,
            ld=LDConfig(lead_pos=175, ld_reference_file="unused"),
        )
    assert len(caught) == 1
    assert caught[0].filename == __file__
    assert PROBES[backend].marker_x(fig, color=NO_DATA_COLOR) == [150]
    assert not PROBES[backend].marker_x(fig, color=LEAD_SNP_COLOR)


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("stacked", [False, True])
def test_precomputed_colours_survive_a_missing_lead(backend, stacked, recwarn):
    frame = pd.DataFrame({"chr": 1, "pos": [150], "p_value": [0.1], "R2": [0.5]})
    plotter = LocusZoomPlotter(species=None, backend=backend)
    plot = plotter.plot_stacked if stacked else plotter.plot
    fig = plot(
        [frame] if stacked else frame,
        chrom=1,
        start=100,
        end=200,
        display=DISPLAY,
        ld=LDConfig(lead_pos=175, ld_col="R2"),
    )
    assert PROBES[backend].marker_x(fig, color=get_ld_color(0.5)) == [150]
    assert not PROBES[backend].marker_x(fig, color=LEAD_SNP_COLOR)
    assert not [w for w in recwarn if issubclass(w.category, UserWarning)]


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("stacked", [False, True])
def test_lifted_lead_identity_drives_ld_labels_and_heatmap(
    backend, stacked, fake_plink
):
    bfile, plink_writes = fake_plink
    frame = pd.DataFrame(
        [
            [1, 100, 1e-301, "sibling", 4, 5],
            [1, 100, 1e-310, "requested", 6, 7],
            [1, 200, 1e-320, "collision", 8, 9],
            [1, 300, 0.1, "tail", 10, 11],
        ],
        columns=["chr", "neglog10p", "p", "variant", "R2", "R2"],
        index=[4, 4, 4, 4],
    )
    original = frame.copy(deep=True)
    heatmap = LDHeatmapInput(
        matrix=pd.DataFrame(np.eye(2)), snp_ids=["requested", "tail"]
    )
    plotter = LocusZoomPlotter(species=None, backend=backend, plink_path="/mock/plink")
    plot = plotter.plot_stacked if stacked else plotter.plot
    ld_by_lead = {
        lead: f"CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n1 {pos} {lead} 1 300 tail {score}\n"
        for lead, pos, score in [
            ("requested", 100, 0.5),
            ("sibling", 100, 0.1),
            ("collision", 200, 0.9),
        ]
    }
    with plink_writes(ld_by_lead):
        fig = plot(
            [frame] if stacked else frame,
            chrom=1,
            start=50,
            end=350,
            columns=ColumnConfig(pos_col="neglog10p", p_col="p", rs_col="variant"),
            ld=LDConfig(lead_pos=100, ld_reference_file=bfile),
            display=DisplayConfig(show_recombination=False, label_top_n=1),
            panels=PanelInputs(ld_heatmap=heatmap),
            liftover=LiftoverConfig(
                lifter=InMemoryLifter(
                    {("chr1", 99): 999, ("chr1", 199): 999, ("chr1", 299): 1199}
                )
            ),
        )
    probe = PROBES[backend]
    assert probe.marker_x(fig, color=get_ld_color(0.5)) == [1200]
    assert probe.marker_points(fig, color=LEAD_SNP_COLOR) == [(1000, 300)]
    assert {
        box.centre[0]
        for box in probe.boxes(fig, 1)
        if box.edgecolor == LEAD_SNP_HIGHLIGHT_COLOR.lower()
    } == {1000}
    if backend == "matplotlib":
        assert [label.get_text() for label in fig.axes[0].texts] == ["requested"]
    pd.testing.assert_frame_equal(frame, original)


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("stacked", [False, True])
def test_filtered_lead_cannot_borrow_a_variant_at_its_lifted_position(
    backend, stacked, fake_plink
):
    """A filtered lead and an absent lead each skip LD for their own panel."""
    bfile, plink_writes = fake_plink
    frame = pd.DataFrame(
        {
            "chr": 1,
            "pos": [100, 200, 300],
            "p_value": [-1.0, 1e-8, 0.01],
            "rs": ["lost", "collision", "tail"],
        },
        index=[4, 4, 4],
    )
    original = frame.copy(deep=True)
    plotter = LocusZoomPlotter(species=None, backend=backend, plink_path="/mock/plink")
    options = dict(
        chrom=1,
        start=50,
        end=350,
        display=DISPLAY,
        ld=LDConfig(lead_pos=100, ld_reference_file="unused"),
        liftover=LiftoverConfig(
            lifter=InMemoryLifter(
                {
                    ("chr1", 99): 999,
                    ("chr1", 199): 999,
                    ("chr1", 249): 1099,
                    ("chr1", 299): 1199,
                }
            )
        ),
        panels=PanelInputs(
            ld_heatmap=LDHeatmapInput(
                matrix=pd.DataFrame(np.eye(2)), snp_ids=["collision", "tail"]
            )
        ),
    )
    with (
        plink_writes(
            {
                "collision": "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2\n1 200 collision 1 300 tail 0.5\n"
            }
        ) as run,
        pytest.warns(UserWarning) as caught,
    ):
        fig = (
            plotter.plot_stacked(
                [frame] * 3,
                lead_positions=[100, 200, 250],
                ld_reference_files=["unused", bfile, "unused"],
                **options,
            )
            if stacked
            else plotter.plot(frame, **options)
        )
    missing = [(1, 100), (3, 250)] if stacked else [(1, 100)]
    assert len(caught) == len(missing)
    probe = PROBES[backend]
    for warning, (number, position) in zip(caught, missing, strict=True):
        assert f"LD colouring for panel {number} skipped" in str(warning.message)
        assert str(position) in str(warning.message)
        assert warning.filename == __file__
        assert not probe.marker_x(fig, number - 1, color=LEAD_SNP_COLOR)
        assert probe.marker_x(fig, number - 1, color=NO_DATA_COLOR) == [1000, 1200]
    assert not [
        box
        for box in probe.boxes(fig, 3 if stacked else 1)
        if box.edgecolor == LEAD_SNP_HIGHLIGHT_COLOR.lower()
    ]
    if stacked:
        run.assert_called_once()
        assert probe.marker_x(fig, 1, color=get_ld_color(0.5)) == [1200]
        assert probe.marker_points(fig, 1, color=LEAD_SNP_COLOR) == [(1000, 8)]
    else:
        run.assert_not_called()
    pd.testing.assert_frame_equal(frame, original)


def test_stacked_lift_preserves_each_panels_minimum_width():
    """One panel can collapse to one target base even when the union is wider."""
    left = pd.DataFrame({"chr": 1, "pos": [150], "p_value": 0.1})
    right = pd.DataFrame({"chr": 1, "pos": [100, 200], "p_value": 0.1})
    lifter = InMemoryLifter({("chr1", 99): 999, ("chr1", 149): 89, ("chr1", 199): 999})
    fig = LocusZoomPlotter(species=None).plot_stacked(
        [left, right],
        chrom=1,
        start=100,
        end=200,
        display=DISPLAY,
        liftover=LiftoverConfig(lifter=lifter),
    )
    assert [ax.get_xlim() for ax in fig.axes] == [(40, 1001), (40, 1001)]


def test_same_position_nonlead_variant_is_excluded_from_lead_labels():
    frame = pd.DataFrame(
        {"chr": 1, "pos": [150, 150], "p_value": [0.1, 1e-8], "rs": ["weak", "strong"]}
    )
    fig = LocusZoomPlotter(species=None).plot(
        frame,
        chrom=1,
        start=100,
        end=200,
        display=DisplayConfig(show_recombination=False, label_top_n=2),
    )
    assert [text.get_text() for text in fig.axes[0].texts] == ["strong"]


class TestLocusZoomPlotterInit:
    """Tests for LocusZoomPlotter initialization."""

    def test_default_species_is_canine(self):
        """Default species should be canine."""
        plotter = LocusZoomPlotter()
        assert plotter.species.key == "canine"

    def test_custom_species(self):
        """Should accept custom species."""
        plotter = LocusZoomPlotter(species="feline")
        assert plotter.species.key == "feline"

    def test_custom_plink_path(self):
        """Should accept custom PLINK path."""
        plotter = LocusZoomPlotter(plink_path="/custom/plink")
        assert plotter.plink_path == "/custom/plink"

    def test_custom_threshold(self):
        """Should accept custom genomewide threshold."""
        plotter = LocusZoomPlotter(genomewide_threshold=5e-8)
        assert plotter.genomewide_threshold == 5e-8


class TestLocusZoomPlotterPlot:
    """Tests for LocusZoomPlotter.plot() method."""

    def test_recombination_overlay_is_on_by_default(
        self, canine_plotter, regional_gwas_df
    ):
        """A species with maps gets a recombination-rate axis over the association."""
        fig = canine_plotter.plot(
            regional_gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
        )
        assert [ax.get_ylabel() for ax in fig.axes] == [
            r"$-\log_{10}$ P",
            "Recombination rate (cM/Mb)",
        ]
        # The fixture's own map: the rate of its row at 1 holds to its row at
        # 1,500,000, whose rate holds to the region's end.
        (recomb_line,) = fig.axes[1].get_lines()
        assert list(recomb_line.get_xdata()) == [1000000, 1500000, 1500000, 2000000]
        assert list(recomb_line.get_ydata()) == [0.5, 0.5, 1.0, 1.0]

    def test_plots_with_gene_track(
        self, canine_plotter, regional_gwas_df, sample_genes_df
    ):
        """Should create plot with gene track when genes_df provided."""
        fig = canine_plotter.plot(
            regional_gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            panels=PanelInputs(genes_df=sample_genes_df),
        )
        # Should have 2 axes (association + gene track)
        assert len(fig.axes) >= 2

    def test_highlights_lead_snp(self, canine_plotter, regional_gwas_df):
        """Should highlight lead SNP when lead_pos provided."""
        lead_pos = regional_gwas_df["pos"].iloc[0]
        fig = canine_plotter.plot(
            regional_gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            ld=LDConfig(lead_pos=lead_pos),
        )
        assert _lead_marker_positions(fig) == [lead_pos]

    def test_custom_column_names(self, canine_plotter):
        """Should work with custom column names."""
        df = pd.DataFrame(
            {
                "chr": 1,
                "snp_id": ["rs1", "rs2", "rs3"],
                "position": [1100000, 1500000, 1900000],
                "pvalue": [1e-8, 1e-5, 1e-3],
            }
        )
        fig = canine_plotter.plot(
            df,
            chrom=1,
            start=1000000,
            end=2000000,
            columns=ColumnConfig(pos_col="position", p_col="pvalue", rs_col="snp_id"),
            display=DisplayConfig(show_recombination=False),
        )
        assert set(PROBES["matplotlib"].marker_x(fig)) == {
            1100000.0,
            1500000.0,
            1900000.0,
        }
        assert _lead_marker_positions(fig) == [1100000.0]

    def test_with_precomputed_ld(self, canine_plotter, regional_gwas_df):
        """Should use pre-computed LD column when provided."""
        df = regional_gwas_df.copy()
        df["R2"] = np.random.default_rng(0).uniform(0, 1, len(df))

        fig = canine_plotter.plot(
            df, chrom=1, start=1000000, end=2000000, ld=LDConfig(ld_col="R2")
        )
        legend = fig.axes[0].get_legend()
        assert legend is not None
        assert legend.get_title().get_text() == LD_LEGEND_TITLE

    def test_with_recombination_data(
        self, canine_plotter, regional_gwas_df, sample_recomb_df
    ):
        """Should plot with recombination overlay when provided."""
        fig = canine_plotter.plot(
            regional_gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            panels=PanelInputs(recomb_df=sample_recomb_df),
        )
        # Each row's rate holds flat to the next row; the last row closes the line.
        (recomb_line,) = fig.axes[1].get_lines()
        assert list(recomb_line.get_xdata()) == [
            1000000, 1200000, 1200000, 1400000, 1400000,
            1600000, 1600000, 1800000, 1800000, 2000000,
        ]  # fmt: skip
        assert list(recomb_line.get_ydata()) == [
            0.5, 0.5, 1.2, 1.2, 2.5, 2.5, 1.8, 1.8, 0.8, 0.8,
        ]  # fmt: skip

    def test_disables_snp_labels(self, canine_plotter, regional_gwas_df):
        """Should not add labels when snp_labels=False."""
        fig = canine_plotter.plot(
            regional_gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(snp_labels=False, show_recombination=False),
        )
        assert list(fig.axes[0].texts) == []

    def test_disables_recombination(self, canine_plotter, regional_gwas_df):
        """Should not show recombination when show_recombination=False."""
        fig = canine_plotter.plot(
            regional_gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )
        assert len(fig.axes) == 1


class TestFloatChromosomeColumn:
    """A float chromosome column filters like its integer twin."""

    @pytest.mark.parametrize("chroms", [[1, 1, 1], [1.0, 1.0, 1.0]])
    def test_regional_plot_draws_the_region_points(self, chroms):
        df = pd.DataFrame(
            {
                "chr": chroms,
                "pos": [1100, 1500, 1900],
                "p_value": [1e-3, 1e-9, 1e-5],
                "rs": ["a", "b", "c"],
            }
        )
        plotter = LocusZoomPlotter(species="canine")

        fig = plotter.plot(
            df,
            chrom=1,
            start=1000,
            end=2000,
            display=DisplayConfig(show_recombination=False),
        )

        assert set(PROBES["matplotlib"].marker_x(fig)) == {1100.0, 1500.0, 1900.0}


class TestSnpIdColumn:
    """The default rs column is optional; one the caller names is required."""

    FRAME = pd.DataFrame({"chr": [1, 1], "pos": [1500, 1600], "p_value": [1e-3, 1e-9]})

    def test_default_rs_column_absent_draws_without_labels(self):
        fig = LocusZoomPlotter(species=None).plot(
            self.FRAME,
            chrom=1,
            start=1000,
            end=2000,
            display=DisplayConfig(show_recombination=False),
        )

        assert set(PROBES["matplotlib"].marker_x(fig)) == {1500.0, 1600.0}
        assert list(fig.axes[0].texts) == []

    def test_named_rs_column_absent_raises(self):
        with pytest.raises(ValidationError, match="rs_col='snp'"):
            LocusZoomPlotter(species=None).plot(
                self.FRAME,
                chrom=1,
                start=1000,
                end=2000,
                columns=ColumnConfig(rs_col="snp"),
                display=DISPLAY,
            )


class TestChromosomeColumn:
    """The chromosome is a named column role; position-only is an opt-in."""

    FRAME = pd.DataFrame(
        {
            "chrom": [1, 2],
            "pos": [1500, 1600],
            "p_value": [1e-3, 1e-9],
            "rs": ["a", "b"],
        }
    )

    @pytest.mark.parametrize("method", ["plot", "plot_stacked"])
    def test_missing_chromosome_column_raises(self, method):
        plotter = LocusZoomPlotter(species=None)
        frame = self.FRAME if method == "plot" else [self.FRAME]

        with pytest.raises(ValidationError, match="'chr'"):
            getattr(plotter, method)(
                frame, chrom=1, start=1000, end=2000, display=DISPLAY
            )

    def test_named_chromosome_column_selects_the_region_chromosome(self):
        fig = LocusZoomPlotter(species=None).plot(
            self.FRAME,
            chrom=1,
            start=1000,
            end=2000,
            columns=ColumnConfig(chrom_col="chrom"),
            display=DISPLAY,
        )

        assert set(PROBES["matplotlib"].marker_x(fig)) == {1500.0}

    def test_chrom_col_none_selects_by_position_only(self):
        fig = LocusZoomPlotter(species=None).plot(
            self.FRAME.drop(columns="chrom"),
            chrom=1,
            start=1000,
            end=2000,
            columns=ColumnConfig(chrom_col=None),
            display=DISPLAY,
        )

        assert set(PROBES["matplotlib"].marker_x(fig)) == {1500.0, 1600.0}


class TestPlotStackedEdgeCases:
    """Tests for plot_stacked() edge cases and error handling."""

    def test_plot_stacked_validates_eqtl_columns(
        self, canine_plotter, tiny_regional_gwas_df
    ):
        """plot_stacked() validates the eQTL frame instead of raising KeyError."""
        from pylocuszoom.eqtl import EQTLValidationError

        # eQTL data with wrong column names
        bad_eqtl_df = pd.DataFrame(
            {
                "position": [1500000],  # Should be 'pos'
                "pval": [1e-6],  # Should be 'p_value'
            }
        )

        with pytest.raises(EQTLValidationError):
            canine_plotter.plot_stacked(
                [tiny_regional_gwas_df],
                chrom=1,
                start=1000000,
                end=2000000,
                display=DisplayConfig(show_recombination=False),
                panels=PanelInputs(eqtl=EqtlInput(data=bad_eqtl_df)),
            )


class TestStackedPlotMismatchedLengths:
    """A per-panel list whose length differs from gwas_dfs raises ValueError."""

    @pytest.mark.parametrize(
        ("option", "value"),
        [
            ("lead_positions", [1500000, 1500000]),
            ("panel_labels", ["A", "B"]),
            ("ld_reference_files", ["/path/to/file1", "/path/to/file2"]),
        ],
    )
    def test_stacked_list_of_the_wrong_length_raises(
        self, regional_plotter, tiny_regional_gwas_df, option, value
    ):
        gwas_dfs = [tiny_regional_gwas_df] * 3

        with pytest.raises(ValueError, match=option):
            regional_plotter.plot_stacked(
                gwas_dfs,
                chrom=1,
                start=1000000,
                end=2000000,
                display=DisplayConfig(show_recombination=False),
                **{option: value},
            )


class TestStackedPlotLeadDetectionCrossChrom:
    """Regression: plot_stacked() lead auto-detection must filter by chromosome.

    Pre-fix bug: when lead_positions is None, the auto-detect loop did
    `df[(df[pos_col] >= start) & (df[pos_col] <= end)]` with no chrom
    filter. On a multi-chromosome GWAS DataFrame, the strongest p-value
    in [start, end] could come from a different chromosome than the
    plotted region, anchoring the diamond marker to the wrong locus.
    """

    def test_lead_autodetect_filters_by_chrom(self, canine_plotter):
        """Lead position must come from the requested chromosome."""
        # Two chromosomes share a position range. The strongest p-value
        # is on chr2 at position 1_500_000, but we are plotting chr1.
        # Pre-fix: lead = chr2's strongest hit. Post-fix: lead = chr1's.
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2", "rs3", "rs4"],
                "chr": [1, 1, 2, 2],
                "pos": [1_200_000, 1_800_000, 1_500_000, 1_900_000],
                "p_value": [1e-5, 1e-3, 1e-12, 1e-10],
            }
        )

        fig = canine_plotter.plot_stacked(
            [gwas_df],
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            columns=ColumnConfig(pos_col="pos", p_col="p_value"),
            display=DisplayConfig(show_recombination=False),
        )

        assert _lead_marker_positions(fig) == [1_200_000], (
            "Lead must be chr1's strongest hit (1_200_000), not chr2's (1_500_000)"
        )


class TestLeadAutoDetectionAgreesAcrossEntryPoints:
    """With no lead given, plot() and plot_stacked([df]) pick the same lead:
    the strongest in-region p-value."""

    def test_plot_auto_detects_the_strongest_hit(self, canine_plotter):
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2", "rs3"],
                "chr": [1, 1, 1],
                "pos": [1_200_000, 1_500_000, 1_800_000],
                "p_value": [1e-3, 1e-9, 1e-5],
            }
        )
        kwargs = dict(
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            display=DisplayConfig(show_recombination=False),
        )
        single = canine_plotter.plot(gwas_df, **kwargs)
        stacked = canine_plotter.plot_stacked([gwas_df], **kwargs)

        assert _lead_marker_positions(single) == [1_500_000]
        assert _lead_marker_positions(stacked) == [1_500_000]


class TestLeadPosBoundary:
    """Pins the lead_pos=1 boundary.

    Smallest valid position (``ge=1`` in config) reaches the association
    panel intact, and the public API rejects ``0`` (1-based genomic coords).
    """

    def test_lead_pos_one_reaches_plot_association(self):
        """lead_pos=1 (smallest valid position) marks the SNP at position 1.

        The SNP at 1 is not the strongest, so a falsy check that dropped the
        lead to None would move the marker to the auto-detected hit.
        """
        plotter = LocusZoomPlotter(species="canine")
        gwas_df = pd.DataFrame(
            {
                "chr": 1,
                "rs": ["rs_lead", "rs2", "rs3"],
                "pos": [1, 100_000, 200_000],
                "p_value": [1e-3, 1e-8, 1e-5],
            }
        )

        fig = plotter.plot(
            gwas_df,
            chrom=1,
            start=1,
            end=300_000,
            columns=ColumnConfig(pos_col="pos", p_col="p_value"),
            display=DisplayConfig(show_recombination=False),
            ld=LDConfig(lead_pos=1),
        )

        assert _lead_marker_positions(fig) == [1.0]

    def test_lead_pos_zero_rejected_at_api(self):
        """Public API enforces genomic coords are 1-based; lead_pos=0 rejected."""
        plotter = LocusZoomPlotter(species="canine")
        gwas_df = pd.DataFrame(
            {
                "rs": ["rs1", "rs2"],
                "pos": [100_000, 200_000],
                "p_value": [1e-8, 1e-5],
            }
        )

        with pytest.raises(ValidationError, match="greater than or equal to 1"):
            plotter.plot(
                gwas_df,
                chrom=1,
                start=1,
                end=300_000,
                columns=ColumnConfig(pos_col="pos", p_col="p_value"),
                display=DisplayConfig(show_recombination=False),
                ld=LDConfig(lead_pos=0),
            )
