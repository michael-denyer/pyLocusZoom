"""Tests for the recombination overlay in regional plots."""

from dataclasses import dataclass
from sys import float_info
from unittest.mock import patch

import pandas as pd
import pytest

from pylocuszoom import DisplayConfig, LiftoverConfig, PanelInputs, ValidationError
from pylocuszoom.exceptions import DataDownloadError
from pylocuszoom.plotter import LocusZoomPlotter
from tests.conftest import write_canine_map_set


def _skip_warnings(caught):
    return [w for w in caught if "Recombination overlay skipped" in str(w.message)]


class TestLocusZoomPlotterRecombination:
    """Tests for recombination data handling."""

    @pytest.mark.parametrize(
        "data, column",
        [
            ({"pos": [1_000_000, 2_000_000]}, "rate"),
            ({"pos": ["near", "far"], "rate": [1, 0]}, "pos"),
            ({"pos": [1_000_000, 2_000_000], "rate": ["high", "low"]}, "rate"),
            ({"pos": [1_000_000, float("inf")], "rate": [1, 0]}, "pos"),
            ({"pos": [1_000_000, pd.NA], "rate": [1, 0]}, "pos"),
            ({"pos": [1_000_000, 2_000_000 + 1j], "rate": [1, 0]}, "pos"),
            ({"pos": [1_000_000, 2_000_000], "rate": [float("inf"), 0]}, "rate"),
            ({"pos": [1_000_000, 2_000_000], "rate": [float("-inf"), 0]}, "rate"),
            ({"pos": [1_000_000, 2_000_000], "rate": [1 + 2j, 0]}, "rate"),
            ({"pos": [1_000_000, 2_000_000], "rate": [1e308, 0]}, "rate"),
            ({"pos": [1_000_000, 2_000_000], "rate": [-1e308, 0]}, "rate"),
            ({"pos": [1_000_000, 2_000_000], "rate": [float_info.max, 0]}, "rate"),
        ],
    )
    def test_supplied_map_validation(self, tiny_regional_gwas_df, data, column):
        with pytest.raises(ValidationError, match=rf"(?s)recomb_df.*'{column}'"):
            LocusZoomPlotter(species=None).plot(
                tiny_regional_gwas_df,
                chrom=1,
                start=1_000_000,
                end=2_000_000,
                panels=PanelInputs(recomb_df=pd.DataFrame(data)),
            )

    @pytest.mark.filterwarnings("error::RuntimeWarning")
    def test_map_at_maximum_supported_rate_draws(self, tiny_regional_gwas_df):
        max_rate = float_info.max / 100
        data = pd.DataFrame({"pos": [1_000_000, 2_000_000], "rate": [max_rate, 0]})
        fig = LocusZoomPlotter(species=None).plot(
            tiny_regional_gwas_df,
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            panels=PanelInputs(recomb_df=data),
        )

        fig.canvas.draw()

        assert fig.axes[1].get_ylim()[1] > max_rate

    @pytest.mark.parametrize("column", ["pos", "rate"])
    def test_supplied_map_rejects_duplicate_column_names(
        self, tiny_regional_gwas_df, column
    ):
        data = pd.DataFrame(
            [[1_000_000, 2, 1], [2_000_000, 0, 0]], columns=["pos", "rate", column]
        )
        with pytest.raises(
            ValidationError, match=rf"(?s)recomb_df.*duplicate.*'{column}'"
        ):
            LocusZoomPlotter(species=None).plot(
                tiny_regional_gwas_df,
                chrom=1,
                start=1_000_000,
                end=2_000_000,
                panels=PanelInputs(recomb_df=data),
            )

    def test_missing_rate_in_supplied_map_leaves_a_gap(self, tiny_regional_gwas_df):
        data = pd.DataFrame(
            {"pos": [1_000_000, 1_500_000, 2_000_000], "rate": [2, pd.NA, 0]}
        )
        fig = LocusZoomPlotter(species=None).plot(
            tiny_regional_gwas_df,
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            panels=PanelInputs(recomb_df=data),
        )

        (line,) = fig.axes[1].get_lines()
        assert list(line.get_xdata()) == [1_000_000, 1_500_000, 1_500_000, 2_000_000]
        assert list(line.get_ydata()[:2]) == [2, 2]
        assert pd.isna(line.get_ydata()[2:]).all()

    @pytest.mark.parametrize(
        "data",
        [
            {},
            {"pos": [1_000_000, 2_000_000], "rate": [pd.NA, pd.NA]},
        ],
    )
    def test_map_without_rates_does_not_add_an_axis(self, tiny_regional_gwas_df, data):
        fig = LocusZoomPlotter(species=None).plot(
            tiny_regional_gwas_df,
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            panels=PanelInputs(recomb_df=pd.DataFrame(data)),
        )
        assert len(fig.axes) == 1

    def test_oversized_rate_in_map_file_skips_overlay(
        self, tiny_regional_gwas_df, tmp_path
    ):
        (tmp_path / "chr1_recomb.tsv").write_text(
            "pos\trate\n1000000\t1.7e308\n2000000\t0\n"
        )
        with pytest.warns(
            UserWarning, match=r"(?s)Recombination overlay skipped.*'rate'"
        ):
            fig = LocusZoomPlotter(species=None, recomb_data_dir=tmp_path).plot(
                tiny_regional_gwas_df, chrom=1, start=1_000_000, end=2_000_000
            )
        assert len(fig.axes) == 1

    def test_disabled_overlay_ignores_the_supplied_map(self, tiny_regional_gwas_df):
        fig = LocusZoomPlotter(species=None).plot(
            tiny_regional_gwas_df,
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            display=DisplayConfig(show_recombination=False),
            panels=PanelInputs(
                recomb_df=pd.DataFrame({"pos": [1_000_000, 2_000_000], "rate": [1, 0]})
            ),
        )
        assert len(fig.axes) == 1

    def test_recombination_accepts_an_unhashable_lifter(
        self, tiny_regional_gwas_df, tmp_path
    ):
        @dataclass
        class Shift:
            offset: int

            def convert_coordinate(self, chrom, pos):
                return [(chrom, pos + self.offset, "+", 1)]

        (tmp_path / "chr1_recomb.tsv").write_text("pos\trate\n1000000\t2\n2000000\t0\n")
        plotter = LocusZoomPlotter(species=None, recomb_data_dir=tmp_path)
        fig = plotter.plot(
            tiny_regional_gwas_df,
            chrom=1,
            start=1_000_000,
            end=2_000_000,
            liftover=LiftoverConfig(lifter=Shift(100), lift_recombination=True),
        )
        (line,) = fig.axes[1].get_lines()
        assert list(line.get_xdata()) == [1_000_100, 2_000_100]
        assert list(line.get_ydata()) == [2, 2]

    def test_caches_recombination_data(self, canine_plotter, tmp_path):
        """A region plotted twice reads its maps once."""
        region = dict(
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(snp_labels=False),
        )
        gwas_df = pd.DataFrame(
            {"chr": 1, "pos": [1100000, 1900000], "p_value": [1e-8, 1e-3]}
        )

        def recomb_rates(fig):
            (line,) = fig.axes[1].get_lines()
            return list(line.get_ydata())

        first = recomb_rates(canine_plotter.plot(gwas_df, **region))
        (tmp_path / "recombination_maps" / "chr1_recomb.tsv").write_text(
            "chr\tpos\trate\tcM\n1\t1000000\t9.0\t0.0\n1\t2000000\t0.0\t9.0\n"
        )
        again = recomb_rates(canine_plotter.plot(gwas_df, **region))
        fresh = LocusZoomPlotter(
            species="canine", recomb_data_dir=canine_plotter.recomb_data_dir
        )

        assert first == again == [0.5, 0.5, 1.0, 1.0]
        assert recomb_rates(fresh.plot(gwas_df, **region)) == [9.0, 9.0]

    def test_recombination_overlay_does_not_distort_primary_ylim(self):
        """Primary y-axis limits should be unchanged when recombination is enabled.

        Regression test: recombination overlay was being plotted on the primary axis
        instead of a twin axis, causing GWAS y-limits to be rescaled by recomb rates.
        """
        plotter = LocusZoomPlotter(species=None)

        gwas_df = pd.DataFrame(
            {
                "rs": [f"rs{i}" for i in range(10)],
                "chr": [1] * 10,
                "pos": list(range(1000000, 2000000, 100000)),
                "p_value": [1e-8, 1e-6, 1e-5, 1e-4, 0.01, 0.05, 0.1, 0.5, 0.8, 0.99],
            }
        )

        recomb_df = pd.DataFrame(
            {
                "pos": [1000000, 1500000, 2000000],
                "rate": [50.0, 100.0, 75.0],  # High rates that would distort y-axis
            }
        )

        # Plot without recombination
        fig_no_recomb = plotter.plot(
            gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(show_recombination=False),
        )
        ax_no_recomb = fig_no_recomb.axes[0]
        ylim_no_recomb = ax_no_recomb.get_ylim()

        # Plot with recombination
        fig_with_recomb = plotter.plot(
            gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            panels=PanelInputs(recomb_df=recomb_df),
        )
        ax_with_recomb = fig_with_recomb.axes[0]
        ylim_with_recomb = ax_with_recomb.get_ylim()

        # Primary y-axis limits should be the same
        assert ylim_no_recomb == ylim_with_recomb, (
            f"Recombination overlay distorted primary y-axis: "
            f"without={ylim_no_recomb}, with={ylim_with_recomb}"
        )


class TestRecombinationDownloadErrors:
    """A map set that cannot be had skips the overlay, never the figure."""

    @pytest.fixture
    def canine(self, cache_home):
        return LocusZoomPlotter(species="canine")

    @staticmethod
    def _download_failed():
        return patch(
            "pylocuszoom.recombination.stream_file",
            side_effect=DataDownloadError("could not download maps"),
        )

    def test_plotting_continues_without_recomb_maps(
        self, canine, tiny_regional_gwas_df
    ):
        with self._download_failed():
            with pytest.warns(UserWarning, match="could not download maps"):
                fig = canine.plot(
                    tiny_regional_gwas_df, chrom=1, start=1000000, end=2000000
                )
        assert [ax.get_ylabel() for ax in fig.axes] == [r"$-\log_{10}$ P"]

    def test_a_skipped_overlay_warns_once_and_points_at_the_caller(
        self, canine, tiny_regional_gwas_df
    ):
        """A file:line inside pylocuszoom tells the user nothing actionable."""
        with self._download_failed(), pytest.warns(UserWarning) as caught:
            canine.plot(tiny_regional_gwas_df, chrom=1, start=1000000, end=2000000)

        assert len(caught) == 1
        assert len(_skip_warnings(caught)) == 1
        assert caught[0].filename == __file__

    def test_plot_stacked_warns_at_its_caller_too(self, canine, tiny_regional_gwas_df):
        with self._download_failed(), pytest.warns(UserWarning) as caught:
            canine.plot_stacked(
                [tiny_regional_gwas_df], chrom=1, start=1000000, end=2000000
            )

        assert [w.filename for w in caught] == [__file__]

    def test_a_failed_download_is_retried_on_the_next_plot(
        self, canine, cache_home, tiny_regional_gwas_df
    ):
        """Failures are not memoised; a region that failed once can recover."""
        with self._download_failed(), pytest.warns(UserWarning):
            canine.plot(tiny_regional_gwas_df, chrom=1, start=1000000, end=2000000)
        write_canine_map_set(
            cache_home / "recombination_maps",
            "chr\tpos\trate\tcM\n1\t1000000\t3.0\t0.0\n1\t2000000\t0.0\t3.0\n",
        )

        fig = canine.plot(tiny_regional_gwas_df, chrom=1, start=1000000, end=2000000)

        assert fig.axes[1].get_ylabel() == "Recombination rate (cM/Mb)"

    def test_an_unwritable_cache_skips_the_overlay_with_one_warning(
        self, tmp_path, monkeypatch, tiny_regional_gwas_df
    ):
        blocker = tmp_path / "not_a_directory"
        blocker.write_text("")
        monkeypatch.setenv("XDG_CACHE_HOME", str(blocker / "cache"))
        plotter = LocusZoomPlotter(species="canine")

        with pytest.warns(UserWarning) as caught:
            fig = plotter.plot(
                tiny_regional_gwas_df, chrom=1, start=1_000_000, end=2_000_000
            )

        assert len(caught) == 1
        assert "Could not write recombination maps" in str(caught[0].message)
        assert fig.get_axes()


class TestRecombinationOptionalDependency:
    """The overlay is skipped when pyliftover is missing and propagates any
    other ImportError, decided by exception type rather than message text."""

    @pytest.fixture
    def plotter(self, cache_home, monkeypatch):
        write_canine_map_set(
            cache_home / "recombination_maps",
            "chr\tpos\trate\tcM\n1\t1500000\t1.0\t0.1\n",
        )
        return LocusZoomPlotter(species="canine", genome_build="canfam4")

    def test_missing_optional_dependency_skips_the_overlay_with_a_warning(
        self, plotter, monkeypatch, serve_chain, tiny_regional_gwas_df
    ):
        import gzip
        import sys

        serve_chain(gzip.compress(b"chain"))
        monkeypatch.setitem(sys.modules, "pyliftover", None)

        with pytest.warns(UserWarning, match="pip install pyliftover") as caught:
            fig = plotter.plot(
                tiny_regional_gwas_df, chrom=1, start=1_000_000, end=2_000_000
            )

        assert len(caught) == 1
        assert [ax.get_ylabel() for ax in fig.axes] == [r"$-\log_{10}$ P"]

    def test_other_import_error_propagates(
        self, plotter, serve_chain, tiny_regional_gwas_df
    ):
        serve_chain(ImportError("pyliftover mentioned but unrelated"))

        with pytest.raises(ImportError, match="mentioned but unrelated"):
            plotter.plot(tiny_regional_gwas_df, chrom=1, start=1_000_000, end=2_000_000)


def test_a_failed_chain_download_warns_once_and_still_plots(
    cache_home, serve_chain, tiny_regional_gwas_df
):
    """The chain is part of the overlay; losing it must not lose the figure."""
    write_canine_map_set(
        cache_home / "recombination_maps",
        "chr\tpos\trate\tcM\n1\t1500000\t1.0\t0.1\n",
    )
    serve_chain(DataDownloadError("simulated chain 404"))
    plotter = LocusZoomPlotter(species="canine", genome_build="canfam4")

    with pytest.warns(UserWarning, match="simulated chain 404") as caught:
        fig = plotter.plot(tiny_regional_gwas_df, chrom=1, start=1000000, end=2000000)

    assert len(caught) == 1
    assert fig.get_axes()


@pytest.mark.parametrize(
    "content", ["", "pos\tcM\n100\t0.1\n", "pos\trate\n100\t1\n200\t2\textra\n"]
)
def test_unreadable_map_warns_once_and_keeps_the_association(
    tmp_path, content, tiny_regional_gwas_df
):
    from tests.figure_probes import PROBES

    (tmp_path / "chr1_recomb.tsv").write_text(content)
    plotter = LocusZoomPlotter(species=None, recomb_data_dir=tmp_path)
    with pytest.warns(
        UserWarning, match="Recombination overlay skipped.*chr1_recomb.tsv"
    ) as caught:
        fig = plotter.plot(
            tiny_regional_gwas_df,
            chrom=1,
            start=1000000,
            end=2000000,
            display=DisplayConfig(snp_labels=False),
        )

    assert len(caught) == 1
    assert set(PROBES["matplotlib"].marker_x(fig)) == {1100000, 1500000, 1900000}
    assert len(fig.axes) == 1
