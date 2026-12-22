"""Regional plots that lift their data to another genome build."""

import warnings

import pandas as pd
import pytest

from pylocuszoom import (
    ColumnConfig,
    DisplayConfig,
    LDConfig,
    LiftoverConfig,
    LocusZoomPlotter,
)
from pylocuszoom._liftover import InMemoryLifter
from pylocuszoom.exceptions import ValidationError


class TestPlotAcrossBuilds:
    """LocusZoomPlotter.plot lifts source-build sumstats before drawing."""

    @pytest.fixture
    def plotter(self):
        return LocusZoomPlotter(species="canine", genome_build="canfam4")

    @pytest.fixture
    def source_gwas_df(self):
        return pd.DataFrame(
            {
                "chr": [1, 1, 1],
                "ps": [1_000, 2_000, 3_000],
                "p_wald": [1e-9, 1e-3, 0.2],
                "rs": ["rsA", "rsB", "rsC"],
            }
        )

    LIFTER = InMemoryLifter(
        {("chr1", 999): 10_999, ("chr1", 1_999): 11_999, ("chr1", 2_999): 12_999}
    )

    @pytest.fixture
    def plot_lifted(self, plotter, source_gwas_df):
        """Plot chr1:500-3500 of ``source_gwas_df`` through a lifter.

        Keyword arguments replace the frame and any ``plot()`` argument.
        """

        def plot_lifted(lifter, frame=source_gwas_df, **overrides):
            arguments = {
                "chrom": 1,
                "start": 500,
                "end": 3_500,
                "columns": ColumnConfig(pos_col="ps", p_col="p_wald"),
                "display": DisplayConfig(show_recombination=False, snp_labels=False),
                "liftover": LiftoverConfig(lifter=lifter),
            }
            return plotter.plot(frame, **{**arguments, **overrides})

        return plot_lifted

    def test_plots_lifted_positions_with_requested_margins(self, plot_lifted):
        fig = plot_lifted(self.LIFTER, ld=LDConfig(lead_pos=1_000))

        ax = fig.axes[0]
        xs = {x for coll in ax.collections for x, _ in coll.get_offsets()}
        assert xs == {11_000, 12_000, 13_000}
        assert ax.get_xlim() == (10_500, 13_500)

    def test_lifted_margins_use_only_surviving_rows_with_duplicate_labels(
        self, plot_lifted, source_gwas_df
    ):
        frame = source_gwas_df.set_axis([0] * len(source_gwas_df))
        lifter = InMemoryLifter({("chr1", 1_999): 11_999})

        fig = plot_lifted(lifter, frame)

        assert fig.axes[0].get_xlim() == (10_500, 13_500)

    @pytest.mark.parametrize("chrom_col", ["chrom", None])
    def test_lifts_a_frame_by_its_configured_chromosome_column(
        self, plot_lifted, source_gwas_df, chrom_col
    ):
        frame = source_gwas_df.drop(columns="chr")
        if chrom_col is not None:
            frame[chrom_col] = source_gwas_df["chr"]
        fig = plot_lifted(
            self.LIFTER,
            frame,
            columns=ColumnConfig(chrom_col=chrom_col, pos_col="ps", p_col="p_wald"),
        )

        xs = {x for coll in fig.axes[0].collections for x, _ in coll.get_offsets()}
        assert xs == {11_000, 12_000, 13_000}

    def test_raises_when_nothing_lifts(self, plot_lifted):
        with pytest.raises(ValueError, match="No SNP in chr1:500-3500 lifted"):
            plot_lifted(
                InMemoryLifter({("chr1", 0): 0}),
                display=DisplayConfig(show_recombination=False),
            )

    def test_warns_when_lead_does_not_lift(self, plot_lifted):
        lifter = InMemoryLifter({("chr1", 1_999): 11_999, ("chr1", 2_999): 12_999})
        with pytest.warns(UserWarning, match="Lead SNP at chr1:1000 did not lift"):
            plot_lifted(lifter, ld=LDConfig(lead_pos=1_000))

    # 1-based 2500 is in the region but is no row of ``source_gwas_df``.
    STRAY_LEAD = 2_500

    def test_warns_when_lead_lifts_outside_the_window(self, plot_lifted):
        lifter = InMemoryLifter({**self.LIFTER._mapping, ("chr1", 2_499): 99_999})
        with pytest.warns(
            UserWarning, match="Lead SNP at chr1:2500 lifted outside the window"
        ):
            fig = plot_lifted(lifter, ld=LDConfig(lead_pos=self.STRAY_LEAD))

        assert fig.axes[0].get_xlim() == (10_500, 13_500)

    def test_warns_when_lead_lifts_onto_another_snp(self, plot_lifted):
        """A lead that is no row must not turn the SNP it lands on into the lead."""
        lifter = InMemoryLifter({**self.LIFTER._mapping, ("chr1", 2_499): 11_999})
        with pytest.warns(
            UserWarning, match="Lead SNP at chr1:2500 is not a SNP of the data"
        ):
            plot_lifted(lifter, ld=LDConfig(lead_pos=self.STRAY_LEAD))

    @pytest.mark.parametrize(
        "lifted_lead, reason",
        [
            (99_999, "lifted outside the window of the region's SNPs"),
            (11_999, "is not a SNP of the data and lifted onto another SNP's position"),
        ],
    )
    def test_an_unusable_lifted_lead_is_an_error_with_ld_reference_file(
        self, plot_lifted, lifted_lead, reason
    ):
        """Outside the window or on another SNP, PLINK is not run for a wrong lead."""
        lifter = InMemoryLifter({**self.LIFTER._mapping, ("chr1", 2_499): lifted_lead})

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            with pytest.raises(
                ValidationError,
                match=f"Lead SNP at chr1:2500 {reason}.*, and LD from "
                "ld_reference_file needs a lead",
            ):
                plot_lifted(
                    lifter,
                    ld=LDConfig(
                        lead_pos=self.STRAY_LEAD, ld_reference_file="/no/such/ref"
                    ),
                    display=DisplayConfig(show_recombination=False),
                )

    def test_plot_stacked_warns_when_a_lead_lifts_outside_the_window(
        self, plotter, source_gwas_df
    ):
        lifter = InMemoryLifter({**self.LIFTER._mapping, ("chr1", 2_499): 99_999})
        with pytest.warns(
            UserWarning, match="Lead SNP at chr1:2500 lifted outside the window"
        ):
            plotter.plot_stacked(
                [source_gwas_df, source_gwas_df],
                chrom=1,
                start=500,
                end=3_500,
                columns=ColumnConfig(pos_col="ps", p_col="p_wald"),
                lead_positions=[self.STRAY_LEAD, 1_000],
                display=DisplayConfig(show_recombination=False, snp_labels=False),
                liftover=LiftoverConfig(lifter=lifter),
            )

    def test_warns_when_the_region_is_rearranged(self, plot_lifted):
        lifter = InMemoryLifter(
            {("chr1", 999): 12_999, ("chr1", 1_999): 11_999, ("chr1", 2_999): 10_999}
        )
        with pytest.warns(UserWarning, match="rearranged between builds"):
            plot_lifted(lifter)

    def test_validates_the_config_before_lifting(self, plot_lifted):
        """A lead lost to liftover is not announced as auto-detected and then refused."""
        lifter = InMemoryLifter({("chr1", 1_999): 11_999, ("chr1", 2_999): 12_999})

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            with pytest.raises(
                ValidationError,
                match="chr1:1000 did not lift to .*, and LD .* needs a lead",
            ):
                plot_lifted(
                    lifter,
                    ld=LDConfig(lead_pos=1_000, ld_reference_file="/no/such/ref"),
                    display=DisplayConfig(show_recombination=False),
                )

    def test_an_invalid_region_is_refused_before_lifting(self, plotter, source_gwas_df):
        with pytest.raises(ValueError, match="must be < end"):
            plotter.plot(
                source_gwas_df,
                chrom=1,
                start=3_500,
                end=500,
                columns=ColumnConfig(pos_col="ps", p_col="p_wald"),
                liftover=LiftoverConfig(lifter=InMemoryLifter({("chr1", 0): 0})),
            )

    def test_plot_stacked_lifts_every_panel_into_one_window(
        self, plotter, source_gwas_df
    ):
        second = source_gwas_df.assign(ps=[1_000, 2_000, 4_000])
        lifter = InMemoryLifter(
            {
                ("chr1", 999): 10_999,
                ("chr1", 1_999): 11_999,
                ("chr1", 2_999): 12_999,
                ("chr1", 3_999): 13_999,
            }
        )

        fig = plotter.plot_stacked(
            [source_gwas_df, second],
            chrom=1,
            start=500,
            end=4_500,
            columns=ColumnConfig(pos_col="ps", p_col="p_wald"),
            lead_positions=[1_000, 4_000],
            display=DisplayConfig(show_recombination=False, snp_labels=False),
            liftover=LiftoverConfig(lifter=lifter),
        )

        top, bottom = fig.axes[0], fig.axes[1]
        top_xs = {x for coll in top.collections for x, _ in coll.get_offsets()}
        bottom_xs = {x for coll in bottom.collections for x, _ in coll.get_offsets()}
        assert top_xs == {11_000, 12_000, 13_000}
        assert bottom_xs == {11_000, 12_000, 14_000}
        assert top.get_xlim() == (10_500, 14_500)

    def test_recombination_uses_the_same_lifter_when_asked(
        self, plotter, source_gwas_df, tmp_path
    ):
        """lift_recombination sends the plotter's maps through the caller's chain."""
        maps = tmp_path / "maps"
        maps.mkdir()
        (maps / "chr1_recomb.tsv").write_text(
            "chr\tpos\trate\tcM\n1\t1000\t0.5\t0.1\n1\t2000\t0.7\t0.2\n"
        )
        lifting = LocusZoomPlotter(
            species="canine",
            genome_build="canfam4",
            recomb_data_dir=str(maps),
        )

        def overlay_positions(lift_recombination):
            fig = lifting.plot(
                source_gwas_df,
                chrom=1,
                start=500,
                end=3_500,
                columns=ColumnConfig(pos_col="ps", p_col="p_wald"),
                display=DisplayConfig(snp_labels=False),
                liftover=LiftoverConfig(
                    lifter=self.LIFTER, lift_recombination=lift_recombination
                ),
            )
            return [x for ax in fig.axes[1:] for x in ax.get_lines()[0].get_xdata()]

        assert overlay_positions(False) == []
        assert overlay_positions(True) == [11_000, 12_000]
