"""Tests for ColocPlotter class."""

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex

from pylocuszoom import ColocConfig, ValidationError
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.coloc_plotter import ColocPlotter
from pylocuszoom.colors import LEAD_SNP_COLOR
from tests.conftest import FIGURE_TYPES
from tests.figure_probes import PROBES


@pytest.fixture
def coloc_gwas_df():
    """Create sample GWAS data with 5 SNPs."""
    return pd.DataFrame(
        {
            "pos": [1000, 2000, 3000, 4000, 5000],
            "p_gwas": [1e-8, 1e-6, 1e-4, 0.01, 0.1],
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
        }
    )


@pytest.fixture
def eqtl_data():
    """Create sample eQTL data with 5 overlapping SNPs."""
    return pd.DataFrame(
        {
            "pos": [1000, 2000, 3000, 4000, 5000],
            "p_eqtl": [1e-7, 1e-5, 1e-3, 0.02, 0.15],
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
        }
    )


@pytest.fixture
def gwas_data_with_ld():
    """Create sample GWAS data with LD column."""
    return pd.DataFrame(
        {
            "pos": [1000, 2000, 3000, 4000, 5000],
            "p_gwas": [1e-8, 1e-6, 1e-4, 0.01, 0.1],
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
            "ld": [1.0, 0.85, 0.65, 0.35, 0.15],
        }
    )


def _dashed_x(ax) -> list:
    """Return the x position of every vertical dashed line on a matplotlib axis."""
    return [
        line.get_xdata()[0]
        for line in ax.get_lines()
        if line.get_linestyle() == "--" and len(set(line.get_xdata())) == 1
    ]


def _dashed_y(ax) -> list:
    """Return the y position of every horizontal dashed line on a matplotlib axis."""
    return [
        line.get_ydata()[0]
        for line in ax.get_lines()
        if line.get_linestyle() == "--" and len(set(line.get_ydata())) == 1
    ]


def _face_hexes(collection) -> list:
    """Return the face colour of every point in a matplotlib scatter, as hex."""
    return [to_hex(rgba) for rgba in collection.get_facecolor()]


def _texts(ax) -> list:
    """Return the string of every text annotation on a matplotlib axis."""
    return [text.get_text() for text in ax.texts]


class TestPlotColoc:
    """Tests for plot_coloc method."""

    def test_returns_figure(self, coloc_gwas_df, eqtl_data):
        """The matplotlib backend returns a matplotlib Figure."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(coloc_gwas_df, eqtl_data)

        assert isinstance(fig, FIGURE_TYPES["matplotlib"])

    def test_ld_coloring(self, gwas_data_with_ld, eqtl_data):
        """Non-lead points take the LD bin colour of their R-squared."""
        from pylocuszoom.coloc_plotter import ColocPlotter
        from pylocuszoom.colors import get_ld_color

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            gwas_data_with_ld,
            eqtl_data,
            config=ColocConfig(ld_col="ld", lead_snp="rs1"),
        )

        others = fig.get_axes()[0].collections[0]
        assert _face_hexes(others) == [
            to_hex(get_ld_color(r2)) for r2 in [0.85, 0.65, 0.35, 0.15]
        ]

    def test_lead_snp_highlighting(self, gwas_data_with_ld, eqtl_data):
        """The named lead SNP is drawn alone, larger, in the lead SNP colour."""
        from pylocuszoom.coloc_plotter import ColocPlotter
        from pylocuszoom.colors import LEAD_SNP_COLOR

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            gwas_data_with_ld,
            eqtl_data,
            config=ColocConfig(ld_col="ld", lead_snp="rs1"),
        )

        lead = fig.get_axes()[0].collections[1]
        assert lead.get_offsets().tolist() == [[8.0, 7.0]]
        assert _face_hexes(lead) == [to_hex(LEAD_SNP_COLOR)]
        assert lead.get_sizes().tolist() == [100]

    def test_auto_select_lead_snp(self, gwas_data_with_ld, eqtl_data):
        """Without a named lead SNP, the strongest combined signal is highlighted."""
        from pylocuszoom.coloc_plotter import ColocPlotter
        from pylocuszoom.colors import LEAD_SNP_COLOR

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            gwas_data_with_ld, eqtl_data, config=ColocConfig(ld_col="ld")
        )

        ax = fig.get_axes()[0]
        lead = ax.collections[1]
        assert lead.get_offsets().tolist() == [[8.0, 7.0]]
        assert _face_hexes(lead) == [to_hex(LEAD_SNP_COLOR)]
        assert "rs1" in _texts(ax)

    def test_significance_lines(self, coloc_gwas_df, eqtl_data):
        """Custom thresholds place the dashed lines at their -log10 values."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, gwas_threshold=1e-5, eqtl_threshold=1e-3
        )

        ax = fig.get_axes()[0]
        assert _dashed_x(ax) == pytest.approx([5.0])
        assert _dashed_y(ax) == pytest.approx([3.0])

    def test_thresholds_default_to_the_plotters_own(self, coloc_gwas_df, eqtl_data):
        """An unsupplied threshold inherits the plotter's, not a module default."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter(genomewide_threshold=1e-3, eqtl_threshold=1e-2)

        fig = plotter.plot_coloc(coloc_gwas_df, eqtl_data)

        ax = fig.get_axes()[0]
        assert _dashed_x(ax) == pytest.approx([3.0])
        assert _dashed_y(ax) == pytest.approx([2.0])

    def test_none_threshold_draws_no_line(self, coloc_gwas_df, eqtl_data):
        """None means no line, and does not fall back to the plotter default."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, gwas_threshold=None, eqtl_threshold=None
        )

        ax = fig.get_axes()[0]
        assert _dashed_x(ax) == []
        assert _dashed_y(ax) == []

    def test_correlation_displayed(self, coloc_gwas_df, eqtl_data):
        """show_correlation=True annotates the axis with Pearson r and its p."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, config=ColocConfig(show_correlation=True)
        )

        correlations = [t for t in _texts(fig.get_axes()[0]) if t.startswith("r = ")]
        assert len(correlations) == 1
        assert "p < 0.001" in correlations[0]

    def test_correlation_skipped_small_n(self):
        """Fewer than three overlapping points draws no correlation annotation."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        gwas_small = pd.DataFrame(
            {
                "pos": [1000, 2000],
                "p_gwas": [1e-8, 1e-6],
                "rs": ["rs1", "rs2"],
            }
        )
        eqtl_small = pd.DataFrame(
            {
                "pos": [1000, 2000],
                "p_eqtl": [1e-7, 1e-5],
                "rs": ["rs1", "rs2"],
            }
        )
        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            gwas_small, eqtl_small, config=ColocConfig(show_correlation=True)
        )

        assert not [t for t in _texts(fig.get_axes()[0]) if t.startswith("r = ")]

    def test_no_ld_uses_na_color(self, coloc_gwas_df, eqtl_data):
        """Without an LD column every point takes the NA grey."""
        from pylocuszoom.coloc_plotter import ColocPlotter
        from pylocuszoom.colors import LD_NA_COLOR

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, config=ColocConfig(ld_col=None)
        )

        points = fig.get_axes()[0].collections[0]
        assert _face_hexes(points) == [to_hex(LD_NA_COLOR)] * len(coloc_gwas_df)

    def test_custom_column_names(self):
        """Renamed columns plot the same points as the canonical names."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        gwas_custom = pd.DataFrame(
            {
                "position": [1000, 2000, 3000],
                "pval": [1e-8, 1e-6, 1e-4],
                "snp_id": ["rs1", "rs2", "rs3"],
            }
        )
        eqtl_custom = pd.DataFrame(
            {
                "position": [1000, 2000, 3000],
                "pval_eqtl": [1e-7, 1e-5, 1e-3],
                "snp_id": ["rs1", "rs2", "rs3"],
            }
        )
        gwas_default = gwas_custom.rename(
            columns={"position": "pos", "pval": "p_gwas", "snp_id": "rs"}
        )
        eqtl_default = eqtl_custom.rename(
            columns={"position": "pos", "pval_eqtl": "p_eqtl", "snp_id": "rs"}
        )

        plotter = ColocPlotter()
        fig = plotter.plot_coloc(
            gwas_custom,
            eqtl_custom,
            config=ColocConfig(
                pos_col="position",
                gwas_p_col="pval",
                eqtl_p_col="pval_eqtl",
                rs_col="snp_id",
            ),
        )
        expected = plotter.plot_coloc(gwas_default, eqtl_default)

        assert (
            fig.get_axes()[0].collections[0].get_offsets().tolist()
            == expected.get_axes()[0].collections[0].get_offsets().tolist()
        )

    def test_custom_figsize(self, coloc_gwas_df, eqtl_data):
        """Test figsize parameter is respected."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()
        fig = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, config=ColocConfig(figsize=(10, 10))
        )
        width, height = fig.get_size_inches()
        assert width == 10
        assert height == 10

    def test_title_displayed(self, coloc_gwas_df, eqtl_data):
        """Test title parameter sets plot title."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()
        fig = plotter.plot_coloc(coloc_gwas_df, eqtl_data, title="Test Coloc Plot")
        axes = fig.get_axes()
        assert len(axes) >= 1
        title_text = axes[0].get_title()
        assert "Test Coloc Plot" in title_text


class TestColocPlotterValidation:
    """Tests for ColocPlotter validation."""

    def test_options_are_keyword_only(self, coloc_gwas_df, eqtl_data):
        """Only the two frames are positional; the config is named."""
        with pytest.raises(TypeError):
            ColocPlotter().plot_coloc(coloc_gwas_df, eqtl_data, ColocConfig())

    @pytest.mark.parametrize(
        "name, value",
        [("gwas_threshold", 0), ("gwas_threshold", 1.5), ("eqtl_threshold", -1e-8)],
    )
    def test_a_threshold_outside_the_unit_interval_raises(
        self, coloc_gwas_df, eqtl_data, name, value
    ):
        """A per-call threshold must be a p-value in (0, 1]."""
        with pytest.raises(ValidationError, match=name):
            ColocPlotter().plot_coloc(coloc_gwas_df, eqtl_data, **{name: value})

    def test_empty_merge_raises_error(self):
        """Test that no overlapping positions raises ValueError."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        gwas = pd.DataFrame(
            {
                "pos": [1000, 2000, 3000],
                "p_gwas": [1e-8, 1e-6, 1e-4],
                "rs": ["rs1", "rs2", "rs3"],
            }
        )
        eqtl = pd.DataFrame(
            {
                "pos": [4000, 5000, 6000],  # No overlap
                "p_eqtl": [1e-7, 1e-5, 1e-3],
                "rs": ["rs4", "rs5", "rs6"],
            }
        )
        plotter = ColocPlotter()
        with pytest.raises(ValueError, match="overlapping"):
            plotter.plot_coloc(gwas, eqtl)

    def test_missing_gwas_columns_raises(self, eqtl_data):
        """Test missing required columns in GWAS df raises ValidationError."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        gwas_missing = pd.DataFrame(
            {
                "pos": [1000, 2000, 3000],
                # Missing p_gwas column
                "rs": ["rs1", "rs2", "rs3"],
            }
        )
        plotter = ColocPlotter()
        with pytest.raises(ValidationError, match="Missing columns"):
            plotter.plot_coloc(gwas_missing, eqtl_data)

    def test_missing_eqtl_columns_raises(self, coloc_gwas_df):
        """Test missing required columns in eQTL df raises ValidationError."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        eqtl_missing = pd.DataFrame(
            {
                # Missing pos column
                "p_eqtl": [1e-7, 1e-5, 1e-3],
                "rs": ["rs1", "rs2", "rs3"],
            }
        )
        plotter = ColocPlotter()
        with pytest.raises(ValidationError, match="Missing columns"):
            plotter.plot_coloc(coloc_gwas_df, eqtl_missing)

    def test_invalid_p_value_raises(self, coloc_gwas_df):
        """Test p-values outside (0, 1] range raises ValidationError."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        eqtl_bad_p = pd.DataFrame(
            {
                "pos": [1000, 2000, 3000],
                "p_eqtl": [0, 1e-5, 1e-3],  # 0 is invalid
                "rs": ["rs1", "rs2", "rs3"],
            }
        )
        plotter = ColocPlotter()
        with pytest.raises(ValidationError, match="values <= 0"):
            plotter.plot_coloc(coloc_gwas_df, eqtl_bad_p)


class TestColocSnpIdColumn:
    """The default rs column is optional; one the caller names is required."""

    FRAME = pd.DataFrame(
        {"pos": [100, 200], "p_gwas": [0.1, 1e-6], "p_eqtl": [0.2, 1e-5]}
    )

    def test_default_rs_column_absent_draws(self):
        fig = ColocPlotter().plot_coloc(self.FRAME, self.FRAME)

        assert sum(len(c.get_offsets()) for c in fig.axes[0].collections) == 2

    def test_named_rs_column_absent_raises(self):
        with pytest.raises(ValidationError, match="rs_col='snp'"):
            ColocPlotter().plot_coloc(
                self.FRAME, self.FRAME, config=ColocConfig(rs_col="snp")
            )


class TestColocPlotterBackends:
    """Tests for ColocPlotter with different backends."""

    @pytest.mark.parametrize("backend_name", BUILTIN_BACKENDS)
    def test_backend_draws_one_panel_with_the_eqtl_line(
        self, backend_name, coloc_gwas_df, eqtl_data
    ):
        """Every backend returns its own figure type, one panel, eQTL line at 5."""
        plotter = ColocPlotter(backend=backend_name)
        fig = plotter.plot_coloc(coloc_gwas_df, eqtl_data)

        probe = PROBES[backend_name]
        assert isinstance(fig, FIGURE_TYPES[backend_name])
        assert probe.panel_count(fig) == 1
        assert probe.hline_levels(fig) == pytest.approx([5.0])

    def test_matplotlib_ld_legend(self, gwas_data_with_ld, eqtl_data):
        """Test matplotlib shows LD legend when ld_col provided."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter(backend="matplotlib")
        fig = plotter.plot_coloc(
            gwas_data_with_ld,
            eqtl_data,
            config=ColocConfig(ld_col="ld", lead_snp="rs1"),
        )
        # Legend should be present
        axes = fig.get_axes()
        assert len(axes) >= 1


class TestColocPlotterEdgeCases:
    """Tests for edge cases in ColocPlotter."""

    def test_single_overlapping_point(self):
        """A lone overlapping point is plotted, with no correlation annotation."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        gwas = pd.DataFrame(
            {
                "pos": [1000],
                "p_gwas": [1e-8],
                "rs": ["rs1"],
            }
        )
        eqtl = pd.DataFrame(
            {
                "pos": [1000],
                "p_eqtl": [1e-7],
                "rs": ["rs1"],
            }
        )
        plotter = ColocPlotter()

        fig = plotter.plot_coloc(gwas, eqtl)

        ax = fig.get_axes()[0]
        assert ax.collections[0].get_offsets().tolist() == [[8.0, 7.0]]
        assert _texts(ax) == []

    def test_nan_p_values_rejected(self):
        """NaN p-values must raise ValidationError rather than blanking axes.

        See pyLocusZoom-3oy / pyLocusZoom-y0l.
        """
        from pylocuszoom.coloc_plotter import ColocPlotter
        from pylocuszoom.exceptions import ValidationError

        gwas = pd.DataFrame(
            {
                "pos": [1000, 2000, 3000],
                "p_gwas": [1e-8, np.nan, 1e-4],
                "rs": ["rs1", "rs2", "rs3"],
            }
        )
        eqtl = pd.DataFrame(
            {
                "pos": [1000, 2000, 3000],
                "p_eqtl": [1e-7, 1e-5, 1e-3],
                "rs": ["rs1", "rs2", "rs3"],
            }
        )
        plotter = ColocPlotter()
        with pytest.raises(ValidationError, match="null"):
            plotter.plot_coloc(gwas, eqtl)

    def test_lead_snp_not_in_data_raises(self, gwas_data_with_ld, eqtl_data):
        """Test invalid lead_snp raises ValueError."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()
        with pytest.raises(ValueError, match="lead_snp"):
            plotter.plot_coloc(
                gwas_data_with_ld,
                eqtl_data,
                config=ColocConfig(ld_col="ld", lead_snp="invalid_rs"),
            )


@pytest.fixture
def gwas_data_with_effects():
    """GWAS data with effect sizes."""
    return pd.DataFrame(
        {
            "pos": [1000, 2000, 3000, 4000, 5000],
            "p_gwas": [1e-8, 1e-6, 0.01, 0.05, 0.1],
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
            "beta_gwas": [
                0.5,
                -0.3,
                0.2,
                -0.1,
                0.4,
            ],  # positive, negative, positive, negative, positive
        }
    )


@pytest.fixture
def eqtl_data_with_effects():
    """eQTL data with effect sizes."""
    return pd.DataFrame(
        {
            "pos": [1000, 2000, 3000, 4000, 5000],
            "p_eqtl": [1e-7, 1e-5, 0.02, 0.04, 0.15],
            "rs": ["rs1", "rs2", "rs3", "rs4", "rs5"],
            "beta_eqtl": [
                0.4,
                -0.2,
                -0.1,
                -0.2,
                0.3,
            ],  # same, same, opposite, same, same
        }
    )


class TestEffectDirectionColoring:
    """Tests for effect direction coloring feature."""

    def test_color_by_effect_basic(
        self, gwas_data_with_effects, eqtl_data_with_effects
    ):
        """color_by_effect colours each point by whether the two betas agree."""
        from pylocuszoom.coloc_plotter import ColocPlotter
        from pylocuszoom.colors import EFFECT_CONGRUENT_COLOR, EFFECT_INCONGRUENT_COLOR

        plotter = ColocPlotter()

        fig = plotter.plot_coloc(
            gwas_data_with_effects,
            eqtl_data_with_effects,
            config=ColocConfig(
                color_by_effect=True,
                gwas_effect_col="beta_gwas",
                eqtl_effect_col="beta_eqtl",
            ),
        )

        congruent, incongruent = (
            to_hex(EFFECT_CONGRUENT_COLOR),
            to_hex(EFFECT_INCONGRUENT_COLOR),
        )
        assert _face_hexes(fig.get_axes()[0].collections[0]) == [
            congruent,
            congruent,
            incongruent,
            congruent,
            congruent,
        ]

    def test_effect_congruent_color(self):
        """Test same direction effects get green color."""
        from pylocuszoom.colors import EFFECT_CONGRUENT_COLOR
        from pylocuszoom.panels.coloc import _get_effect_agreement_color

        # Both positive
        assert _get_effect_agreement_color(0.5, 0.4) == EFFECT_CONGRUENT_COLOR
        # Both negative
        assert _get_effect_agreement_color(-0.3, -0.2) == EFFECT_CONGRUENT_COLOR

    def test_effect_incongruent_color(self):
        """Test opposite direction effects get red color."""
        from pylocuszoom.colors import EFFECT_INCONGRUENT_COLOR
        from pylocuszoom.panels.coloc import _get_effect_agreement_color

        # Positive GWAS, negative eQTL
        assert _get_effect_agreement_color(0.5, -0.2) == EFFECT_INCONGRUENT_COLOR
        # Negative GWAS, positive eQTL
        assert _get_effect_agreement_color(-0.3, 0.4) == EFFECT_INCONGRUENT_COLOR

    def test_color_by_effect_without_cols_raises(self, coloc_gwas_df, eqtl_data):
        """Test color_by_effect=True without effect cols raises ValueError."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        # Missing both columns
        with pytest.raises(ValueError, match="color_by_effect.*requires"):
            plotter.plot_coloc(
                coloc_gwas_df, eqtl_data, config=ColocConfig(color_by_effect=True)
            )

        # Missing eqtl_effect_col
        with pytest.raises(ValueError, match="color_by_effect.*requires"):
            plotter.plot_coloc(
                coloc_gwas_df,
                eqtl_data,
                config=ColocConfig(color_by_effect=True, gwas_effect_col="beta_gwas"),
            )

    def test_effect_nan_handled(self):
        """Test NaN effects get grey color."""
        from pylocuszoom.colors import LD_NA_COLOR
        from pylocuszoom.panels.coloc import _get_effect_agreement_color

        # NaN GWAS effect
        assert _get_effect_agreement_color(np.nan, 0.4) == LD_NA_COLOR
        # NaN eQTL effect
        assert _get_effect_agreement_color(0.5, np.nan) == LD_NA_COLOR
        # Both NaN
        assert _get_effect_agreement_color(np.nan, np.nan) == LD_NA_COLOR

    def test_effect_legend_matplotlib(
        self, gwas_data_with_effects, eqtl_data_with_effects
    ):
        """Test effect direction legend shown for matplotlib backend."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter(backend="matplotlib")
        fig = plotter.plot_coloc(
            gwas_data_with_effects,
            eqtl_data_with_effects,
            config=ColocConfig(
                color_by_effect=True,
                gwas_effect_col="beta_gwas",
                eqtl_effect_col="beta_eqtl",
            ),
        )
        # Check that legend exists on axis
        axes = fig.get_axes()
        assert len(axes) >= 1
        legend = axes[0].get_legend()
        assert legend is not None
        # Check legend has expected labels
        labels = [t.get_text() for t in legend.get_texts()]
        assert "Same direction" in labels
        assert "Opposite direction" in labels

    def test_missing_effect_column_raises(
        self, gwas_data_with_effects, eqtl_data_with_effects
    ):
        """Test missing effect column in data raises ValueError."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        # Wrong GWAS effect column name
        with pytest.raises(
            ValueError,
            match="gwas_effect_col='wrong_col' names no column of the GWAS data",
        ):
            plotter.plot_coloc(
                gwas_data_with_effects,
                eqtl_data_with_effects,
                config=ColocConfig(
                    color_by_effect=True,
                    gwas_effect_col="wrong_col",
                    eqtl_effect_col="beta_eqtl",
                ),
            )


class TestH4PosteriorDisplay:
    """Tests for H4 posterior probability display."""

    def test_h4_range_validation(self, coloc_gwas_df, eqtl_data):
        """Test h4_posterior must be in [0, 1]."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        # Invalid: < 0
        with pytest.raises(ValueError, match="h4_posterior"):
            plotter.plot_coloc(
                coloc_gwas_df, eqtl_data, config=ColocConfig(h4_posterior=-0.1)
            )

        # Invalid: > 1
        with pytest.raises(ValueError, match="h4_posterior"):
            plotter.plot_coloc(
                coloc_gwas_df, eqtl_data, config=ColocConfig(h4_posterior=1.5)
            )

    def test_h4_formatting(self, coloc_gwas_df, eqtl_data):
        """Test H4 is formatted to 3 decimal places."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter(backend="matplotlib")
        fig = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, config=ColocConfig(h4_posterior=0.95123456)
        )
        # Check that text annotation exists
        axes = fig.get_axes()
        assert len(axes) >= 1
        # Find H4 text in annotations
        texts = [child.get_text() for child in axes[0].texts]
        h4_texts = [t for t in texts if "H4 PP" in t]
        assert len(h4_texts) == 1
        assert "H4 PP = 0.951" in h4_texts[0]

    def test_h4_with_correlation(self, coloc_gwas_df, eqtl_data):
        """Test both H4 and correlation are displayed together."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter(backend="matplotlib")
        fig = plotter.plot_coloc(
            coloc_gwas_df,
            eqtl_data,
            config=ColocConfig(h4_posterior=0.95, show_correlation=True),
        )
        axes = fig.get_axes()
        texts = [child.get_text() for child in axes[0].texts]
        # Both annotations should be present
        h4_texts = [t for t in texts if "H4 PP" in t]
        corr_texts = [t for t in texts if "r = " in t]
        assert len(h4_texts) >= 1
        assert len(corr_texts) >= 1

    def test_h4_boundary_values(self, coloc_gwas_df, eqtl_data):
        """H4 of 0 and of 1 are accepted and annotated to three decimals."""
        from pylocuszoom.coloc_plotter import ColocPlotter

        plotter = ColocPlotter()

        zero = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, config=ColocConfig(h4_posterior=0)
        )
        one = plotter.plot_coloc(
            coloc_gwas_df, eqtl_data, config=ColocConfig(h4_posterior=1)
        )

        assert "H4 PP = 0.000" in _texts(zero.get_axes()[0])
        assert "H4 PP = 1.000" in _texts(one.get_axes()[0])


class TestColocConfigIntegration:
    """Tests for ColocConfig integration with ColocPlotter."""

    def test_config_to_plot_params(
        self, gwas_data_with_effects, eqtl_data_with_effects
    ):
        """Test ColocConfig values can drive plot_coloc parameters."""
        from pylocuszoom.coloc_plotter import ColocPlotter
        from pylocuszoom.config import ColocConfig

        config = ColocConfig(
            color_by_effect=True,
            gwas_effect_col="beta_gwas",
            eqtl_effect_col="beta_eqtl",
            h4_posterior=0.95,
            show_correlation=False,
            figsize=(10.0, 10.0),
        )

        plotter = ColocPlotter()
        fig = plotter.plot_coloc(
            gwas_data_with_effects,
            eqtl_data_with_effects,
            config=ColocConfig(
                color_by_effect=config.color_by_effect,
                gwas_effect_col=config.gwas_effect_col,
                eqtl_effect_col=config.eqtl_effect_col,
                h4_posterior=config.h4_posterior,
                show_correlation=config.show_correlation,
                figsize=config.figsize,
            ),
        )
        assert fig is not None
        # Check figsize was applied
        width, height = fig.get_size_inches()
        assert width == 10.0
        assert height == 10.0

    def test_invalid_config_caught(self):
        """Test invalid ColocConfig raises ValidationError."""
        from pylocuszoom.config import ColocConfig
        from pylocuszoom.exceptions import ValidationError

        # color_by_effect without effect columns
        with pytest.raises(ValidationError, match="color_by_effect"):
            ColocConfig(color_by_effect=True)

        # h4_posterior out of range
        with pytest.raises(ValidationError, match="h4_posterior"):
            ColocConfig(h4_posterior=1.5)


class TestLeadSelectionRules:
    """When plot_coloc picks a lead variant, and when it picks none."""

    @staticmethod
    def _frames():
        gwas = pd.DataFrame(
            {
                "pos": [100, 200, 300],
                "p_gwas": [1e-8, 1e-3, 0.4],
                "rs": ["rs1", "rs2", "rs3"],
                "ld": [1.0, 0.6, 0.1],
            }
        )
        eqtl = pd.DataFrame(
            {
                "pos": [100, 200, 300],
                "p_eqtl": [1e-6, 1e-2, 0.5],
                "rs": ["rs1", "rs2", "rs3"],
            }
        )
        return gwas, eqtl

    @staticmethod
    def _lead(fig):
        """The GWAS -log10(p) of the lead marker, and the labels on the panel."""
        ax = fig.axes[0]
        return (
            PROBES["matplotlib"].marker_x(fig, color=LEAD_SNP_COLOR),
            [text.get_text() for text in ax.texts if text.get_text().startswith("rs")],
        )

    def test_auto_selects_the_strongest_combined_signal_when_ld_is_present(self):
        gwas, eqtl = self._frames()

        fig = ColocPlotter().plot_coloc(gwas, eqtl, config=ColocConfig(ld_col="ld"))

        assert self._lead(fig) == ([8.0], ["rs1"])

    def test_no_lead_without_ld_and_without_a_named_snp(self):
        gwas, eqtl = self._frames()

        fig = ColocPlotter().plot_coloc(gwas, eqtl, config=ColocConfig(ld_col=None))

        assert self._lead(fig) == ([], [])

    def test_a_named_lead_snp_beats_the_auto_selection(self):
        gwas, eqtl = self._frames()

        fig = ColocPlotter().plot_coloc(
            gwas, eqtl, config=ColocConfig(ld_col="ld", lead_snp="rs3")
        )

        assert self._lead(fig) == ([pytest.approx(-np.log10(0.4))], ["rs3"])

    def test_named_lead_snp_without_an_rs_column_raises(self):
        gwas, eqtl = self._frames()
        gwas, eqtl = gwas.drop(columns=["rs"]), eqtl.drop(columns=["rs"])

        with pytest.raises(ValueError, match="rs_col not found"):
            ColocPlotter().plot_coloc(
                gwas, eqtl, config=ColocConfig(rs_col=None, lead_snp="rs1")
            )


class TestColocColumnOwnership:
    @pytest.mark.parametrize("with_ld", [False, True])
    def test_disabled_effect_coloring_ignores_missing_effect_columns(self, with_ld):
        gwas = pd.DataFrame(
            {"pos": [10, 20, 30], "p_gwas": [0.1, 0.01, 0.001], "ld": [0.1, 0.5, 1.0]}
        )
        eqtl = pd.DataFrame({"pos": [10, 20, 30], "p_eqtl": [0.2, 0.02, 0.002]})
        plotter = ColocPlotter()
        options = dict(rs_col=None, ld_col="ld" if with_ld else None)
        expected = (
            plotter.plot_coloc(gwas, eqtl, config=ColocConfig(**options))
            .axes[0]
            .collections[0]
        )
        actual = (
            plotter.plot_coloc(
                gwas,
                eqtl,
                config=ColocConfig(
                    **options,
                    color_by_effect=False,
                    gwas_effect_col="absent_beta",
                    eqtl_effect_col="absent_slope",
                ),
            )
            .axes[0]
            .collections[0]
        )
        np.testing.assert_array_equal(actual.get_offsets(), expected.get_offsets())
        np.testing.assert_array_equal(
            actual.get_facecolors(), expected.get_facecolors()
        )

    @pytest.mark.parametrize("extra_column", ["beta_gwas", "neglog10_gwas"])
    def test_unselected_columns_cannot_change_scatter(self, extra_column):
        gwas = pd.DataFrame(
            {"pos": [10, 20, 30], "p_gwas": [0.1, 0.01, 0.001], "beta": [1, 1, 1]}
        )
        eqtl = pd.DataFrame(
            {"pos": [10, 20, 30], "p_eqtl": [0.2, 0.02, 0.002], "effect": [-1, -1, -1]}
        )
        config = ColocConfig(
            rs_col=None,
            color_by_effect=True,
            gwas_effect_col="beta",
            eqtl_effect_col="effect",
        )
        plotter = ColocPlotter()
        before = plotter.plot_coloc(gwas, eqtl, config=config).axes[0].collections[0]
        if extra_column == "beta_gwas":
            gwas = gwas.assign(beta_gwas=-1)
        else:
            eqtl = eqtl.assign(neglog10_gwas=-1)
        after = plotter.plot_coloc(gwas, eqtl, config=config).axes[0].collections[0]
        np.testing.assert_array_equal(after.get_facecolors(), before.get_facecolors())
        np.testing.assert_array_equal(after.get_offsets(), before.get_offsets())

    @pytest.mark.parametrize("role", ["effect", "ld"])
    def test_gwas_field_cannot_be_borrowed_from_eqtl(self, role):
        gwas = pd.DataFrame({"pos": [10, 20], "p_gwas": [0.1, 0.01]})
        eqtl = pd.DataFrame(
            {"pos": [10, 20], "p_eqtl": [0.2, 0.02], "beta": [-1, -1], "ld": [0.5, 1]}
        )
        options = (
            dict(color_by_effect=True, gwas_effect_col="beta", eqtl_effect_col="beta")
            if role == "effect"
            else dict(ld_col="ld")
        )
        with pytest.raises(ValueError, match="GWAS"):
            ColocPlotter().plot_coloc(
                gwas, eqtl, config=ColocConfig(rs_col=None, **options)
            )


def test_coloc_matches_chromosome_and_position(coloc_gwas_df, eqtl_data):
    gwas = coloc_gwas_df.assign(chr=1)
    eqtl = eqtl_data.assign(chr=["chr2", "chr1", "chr2", "chr2", "chr2"])
    ax = ColocPlotter().plot_coloc(gwas, eqtl).axes[0]
    np.testing.assert_allclose(ax.collections[0].get_offsets(), [[6, 5]])

    with pytest.raises(ValidationError, match="overlap"):
        ColocPlotter().plot_coloc(gwas, eqtl.assign(chr="chr2"))


@pytest.mark.parametrize(
    "positions", [[np.nan] * 3, [0, 1, 2], [1, 2.5, 3], [1, 2, np.inf]]
)
def test_coloc_rejects_invalid_absolute_positions(positions):
    gwas = pd.DataFrame({"chr": 1, "pos": positions, "p_gwas": [0.1, 0.01, 0.001]})
    eqtl = gwas.rename(columns={"p_gwas": "p_eqtl"})
    with pytest.raises(ValidationError, match="'pos'.*positive integers"):
        ColocPlotter().plot_coloc(gwas, eqtl)


@pytest.mark.parametrize("scoped", ["gwas", "eqtl"])
def test_coloc_one_sided_single_chromosome_matches_position(
    coloc_gwas_df, eqtl_data, scoped
):
    expected = ColocPlotter().plot_coloc(coloc_gwas_df, eqtl_data).axes[0]
    gwas = coloc_gwas_df.assign(chr=1) if scoped == "gwas" else coloc_gwas_df
    eqtl = eqtl_data.assign(chr=1) if scoped == "eqtl" else eqtl_data
    ax = ColocPlotter().plot_coloc(gwas, eqtl).axes[0]
    np.testing.assert_allclose(
        ax.collections[0].get_offsets(), expected.collections[0].get_offsets()
    )


@pytest.mark.parametrize("scoped", ["gwas", "eqtl"])
def test_coloc_rejects_one_sided_multi_chromosome(coloc_gwas_df, eqtl_data, scoped):
    chroms = [1, 1, 2, 2, 2]
    gwas = coloc_gwas_df.assign(chr=chroms) if scoped == "gwas" else coloc_gwas_df
    eqtl = eqtl_data.assign(chr=chroms) if scoped == "eqtl" else eqtl_data
    with pytest.raises(ValidationError, match="chromosome"):
        ColocPlotter().plot_coloc(gwas, eqtl)


def test_coloc_custom_chromosome_column_required_on_both(coloc_gwas_df, eqtl_data):
    gwas = coloc_gwas_df.assign(chrom=1)
    with pytest.raises(ValidationError, match="'chrom'"):
        ColocPlotter().plot_coloc(
            gwas, eqtl_data, config=ColocConfig(chrom_col="chrom")
        )
