"""Tests for PheWAS data validation."""

import pandas as pd
import pytest

from pylocuszoom import PheWASValidationError, StatsPlotter
from pylocuszoom.backends import BUILTIN_BACKENDS
from pylocuszoom.utils import ValidationError
from tests.figure_probes import INTERACTIVE_BACKENDS, PROBES


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("column", ["neglog10p", "_group", "_marker", "y_pos"])
def test_phewas_phenotype_survives_derived_columns(backend, column):
    frame = pd.DataFrame(
        {column: ["alpha", "beta"], "p_value": [0.1, 0.01]}, index=[7, 7]
    )
    fig = StatsPlotter(backend=backend).plot_phewas(frame, "rs1", phenotype_col=column)
    assert PROBES[backend].ytick_labels(fig) == ["beta", "alpha"]


@pytest.mark.parametrize("backend", BUILTIN_BACKENDS)
@pytest.mark.parametrize("index_name", ["p_value", "category", "_group"])
def test_phewas_named_row_index_does_not_override_roles(backend, index_name):
    frame = pd.DataFrame(
        {"id": ["alpha", "beta"], "pval": [0.1, 0.01], "group": ["g", "g"]},
        index=pd.Index([3, 3], name=index_name),
    )
    fig = StatsPlotter(backend=backend).plot_phewas(
        frame, "rs1", phenotype_col="id", category_col="group", p_col="pval"
    )
    assert PROBES[backend].ytick_labels(fig) == ["beta", "alpha"]


def test_phewas_rejects_an_ambiguous_effect_column():
    frame = pd.DataFrame(
        [["alpha", 0.01, -1, 1]], columns=["phenotype", "p_value", "beta", "beta"]
    )
    with pytest.raises(PheWASValidationError, match="effect_col.*beta"):
        StatsPlotter().plot_phewas(frame, "rs1", effect_col="beta")


@pytest.mark.parametrize("column", ["_marker", "p{raw}", "{}"])
def test_phewas_invalid_probability_names_the_source_column(column):
    frame = pd.DataFrame({"phenotype": ["A"], column: [1.5]})
    with pytest.raises(PheWASValidationError) as caught:
        StatsPlotter().plot_phewas(frame, "rs1", p_col=column)
    assert f"Column '{column}'" in str(caught.value)


def test_phewas_ignores_unrelated_column_with_none_label():
    frame = pd.DataFrame({"phenotype": ["A"], "p_value": [0.05], None: [-17]})
    fig = StatsPlotter().plot_phewas(frame, "rs1")
    assert PROBES["matplotlib"].ytick_labels(fig) == ["A"]


def test_phewas_contract_valid():
    """Test validation passes for valid PheWAS DataFrame."""
    from pylocuszoom.schemas import phewas_plot_spec
    from pylocuszoom.validation import check

    df = pd.DataFrame(
        {
            "phenotype": ["Height", "BMI", "T2D"],
            "p_value": [1e-10, 0.05, 1e-5],
            "category": ["Anthropometric", "Anthropometric", "Metabolic"],
        }
    )
    # Should not raise
    check(df, phewas_plot_spec())


def test_phewas_contract_missing_column():
    """Test validation fails for missing required column."""
    from pylocuszoom.schemas import phewas_plot_spec
    from pylocuszoom.validation import check

    df = pd.DataFrame(
        {
            "phenotype": ["Height", "BMI"],
            # missing p_value
        }
    )
    with pytest.raises(ValidationError, match="p_value"):
        check(df, phewas_plot_spec())


def test_phewas_contract_takes_no_category_col():
    """The category column is optional at render time, so the validator
    must not accept a name it cannot check."""
    from pylocuszoom.schemas import phewas_plot_spec
    from pylocuszoom.validation import check

    df = pd.DataFrame({"phenotype": ["Height"], "p_value": [1e-10]})
    with pytest.raises(TypeError, match="category_col"):
        check(df, phewas_plot_spec(category_col="category"))


def test_phewas_contract_optional_effect():
    """Test validation allows optional effect_size column."""
    from pylocuszoom.schemas import phewas_plot_spec
    from pylocuszoom.validation import check

    df = pd.DataFrame(
        {
            "phenotype": ["Height", "BMI"],
            "p_value": [1e-10, 0.05],
            "effect_size": [0.5, -0.2],
            "se": [0.1, 0.05],
        }
    )
    # Should not raise
    check(df, phewas_plot_spec())


class TestPheWASNaNCategory:
    """Tests for PheWAS NaN category handling.

    Bug fix: pyLocusZoom-wej
    PheWAS rows with NaN category values were silently dropped because
    NaN == NaN is False in pandas.
    """

    @pytest.mark.parametrize("categorical", [False, True])
    def test_phewas_nan_category_included_in_plot(self, categorical):
        """Rows with NaN category should be included, not silently dropped."""
        import numpy as np

        # Create PheWAS data with NaN category
        phewas_df = pd.DataFrame(
            {
                "phenotype": ["Phenotype_A", "Phenotype_B", "Phenotype_C"],
                "p_value": [0.01, 0.001, 0.05],
                "category": ["cat1", np.nan, "cat2"],  # Row B has NaN
            }
        )
        if categorical:
            phewas_df["category"] = phewas_df["category"].astype("category")

        plotter = StatsPlotter()
        fig = plotter.plot_phewas(
            phewas_df,
            variant_id="rs12345",  # Required argument
            phenotype_col="phenotype",
            p_col="p_value",
            category_col="category",
        )

        # Get all scatter points from the figure
        # Each phenotype should have exactly one point
        ax = fig.axes[0]
        all_y_data = []
        for collection in ax.collections:
            offsets = collection.get_offsets()
            if len(offsets) > 0:
                all_y_data.extend(offsets[:, 1].tolist())

        # Should have 3 points (one for each phenotype including NaN category)
        assert len(all_y_data) == 3, (
            f"Expected 3 points (including NaN category row), got {len(all_y_data)}"
        )


@pytest.mark.parametrize("backend", INTERACTIVE_BACKENDS)
@pytest.mark.parametrize(
    "column,options,effect,marker",
    [
        ("OR", {}, 0.5, "triangle-down"),
        ("OR", {}, 2.0, "triangle-up"),
        ("or", {}, 1.0, "triangle-up"),
        ("study_ratio", {"effect_null": 1.0}, 0.5, "triangle-down"),
        ("beta", {}, 0.5, "triangle-up"),
        ("beta", {}, -0.5, "triangle-down"),
        ("neglog10p", {}, -0.5, "triangle-down"),
        ("_group", {}, -0.5, "triangle-down"),
    ],
)
def test_phewas_effect_direction_is_relative_to_the_null(
    backend, column, options, effect, marker
):
    frame = pd.DataFrame(
        {
            "phenotype": ["A", "B"],
            "p_value": [0.1, 0.2],
            column: pd.array([effect, pd.NA], dtype="Float64"),
        }
    )
    fig = StatsPlotter(backend=backend).plot_phewas(
        frame, "rs1", effect_col=column, **options
    )
    assert PROBES[backend].marker_symbols(fig) == {marker, "circle"}


@pytest.mark.parametrize(
    "effect_null",
    [10**500, -(10**500), float("nan"), float("inf")],
    ids=["too-large", "too-small", "nan", "infinite"],
)
def test_phewas_rejects_unrepresentable_effect_null(effect_null):
    frame = pd.DataFrame({"phenotype": ["A"], "p_value": [0.1], "beta": [0.5]})
    with pytest.raises(PheWASValidationError, match="effect_null"):
        StatsPlotter().plot_phewas(
            frame, "rs1", effect_col="beta", effect_null=effect_null
        )
