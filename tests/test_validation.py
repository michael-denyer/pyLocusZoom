"""Tests for the ColumnSpec validation engine."""

import numpy as np
import pandas as pd
import pytest
from hypothesis import given

from pylocuszoom.exceptions import ValidationError
from pylocuszoom.schemas import EXONS_PLOT, GENES_PLOT, gwas_plot_spec
from pylocuszoom.validation import Column, ColumnSpec, check
from tests.strategies import gwas_dataframes, pvalues, pvalues_invalid


class TestRequiredColumns:
    """Test the required-columns rule."""

    def test_all_columns_present(self):
        """No error when all required columns exist."""
        df = pd.DataFrame({"a": [1], "b": [2], "c": [3]})
        check(df, ColumnSpec(name="test_df", columns=(Column("a"), Column("b"))))

    def test_missing_single_column(self):
        """Error message includes missing and available columns."""
        df = pd.DataFrame({"a": [1]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="test_df", columns=(Column("a"), Column("b"))))

        error_msg = str(exc_info.value)
        assert "test_df validation failed" in error_msg
        assert "Missing columns: ['b']" in error_msg
        assert "Available: ['a']" in error_msg

    def test_missing_multiple_columns(self):
        """Error lists all missing columns."""
        df = pd.DataFrame({"a": [1]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df", columns=(Column("a"), Column("b"), Column("c"))
                ),
            )

        assert "Missing columns: ['b', 'c']" in str(exc_info.value)

    def test_empty_columns_list(self):
        """No error when no columns required."""
        df = pd.DataFrame({"a": [1]})
        check(df, ColumnSpec(name="test_df"))


class TestNumericColumns:
    """Test the numeric-dtype rule."""

    def test_numeric_int_column(self):
        """No error for integer column."""
        df = pd.DataFrame({"a": [1, 2, 3]})
        check(df, ColumnSpec(name="test_df", columns=(Column("a", "numeric"),)))

    def test_numeric_float_column(self):
        """No error for float column."""
        df = pd.DataFrame({"a": [1.5, 2.5, 3.5]})
        check(df, ColumnSpec(name="test_df", columns=(Column("a", "numeric"),)))

    def test_non_numeric_string_column(self):
        """Error for string column."""
        df = pd.DataFrame({"a": ["x", "y", "z"]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="test_df", columns=(Column("a", "numeric"),)))

        error_msg = str(exc_info.value)
        assert "Column 'a' must be numeric" in error_msg
        assert "str" in error_msg or "object" in error_msg

    def test_multiple_non_numeric_columns(self):
        """Error lists all non-numeric columns."""
        df = pd.DataFrame({"a": ["x", "y"], "b": ["p", "q"], "c": [1, 2]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(Column("a", "numeric"), Column("b", "numeric")),
                ),
            )

        error_msg = str(exc_info.value)
        assert "Column 'a' must be numeric" in error_msg
        assert "Column 'b' must be numeric" in error_msg

    def test_skip_missing_columns(self):
        """Don't check dtype for columns that don't exist."""
        df = pd.DataFrame({"a": [1, 2, 3]})
        check(
            df,
            ColumnSpec(
                name="test_df", columns=(Column("b", "numeric", required=False),)
            ),
        )

    def test_non_numeric_column_short_circuits_its_range_rule(self):
        """A non-numeric column reports a dtype error, never a TypeError."""
        df = pd.DataFrame({"a": ["x", "y", "z"]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(Column("a", "numeric", low=0, high=1),),
                ),
            )

        error_msg = str(exc_info.value)
        assert "Column 'a' must be numeric" in error_msg
        assert "values" not in error_msg


class TestRangeRules:
    """Test the numeric-range rule."""

    def test_values_within_range(self):
        """No error when all values within bounds."""
        df = pd.DataFrame({"p": [0.1, 0.5, 0.9]})
        check(
            df,
            ColumnSpec(name="test_df", columns=(Column("p", low=0, high=1),)),
        )

    def test_values_exceed_max(self):
        """Error when values exceed max."""
        df = pd.DataFrame({"p": [0.5, 1.5, 2.0]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="test_df", columns=(Column("p", high=1),)))

        assert "Column 'p': 2 values > 1" in str(exc_info.value)

    def test_values_below_min(self):
        """Error when values below min."""
        df = pd.DataFrame({"p": [-1.0, 0.0, 0.5]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="test_df", columns=(Column("p", low=0),)))

        assert "Column 'p': 1 values < 0" in str(exc_info.value)

    def test_nan_values_ignored_in_range_check(self):
        """NaN values should be skipped during range validation."""
        df = pd.DataFrame({"p": [0.1, np.nan, 0.5, np.nan, 0.9]})
        check(
            df,
            ColumnSpec(name="test_df", columns=(Column("p", low=0, high=1),)),
        )

    def test_all_nan_column_passes_range_check(self):
        """Column with all NaN values should pass range check."""
        df = pd.DataFrame({"p": [np.nan, np.nan, np.nan]})
        check(
            df,
            ColumnSpec(name="test_df", columns=(Column("p", low=0, high=1),)),
        )

    def test_exclusive_min(self):
        """Error when values equal to exclusive min."""
        df = pd.DataFrame({"p": [0.0, 0.5, 1.0]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(Column("p", low=0, exclusive=True),),
                ),
            )

        assert "Column 'p': 1 values <= 0" in str(exc_info.value)

    def test_exclusive_max(self):
        """Error when values equal to exclusive max."""
        df = pd.DataFrame({"p": [0.0, 0.5, 1.0]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(Column("p", high=1, exclusive=True),),
                ),
            )

        assert "Column 'p': 1 values >= 1" in str(exc_info.value)

    def test_min_and_max(self):
        """Check both bounds."""
        df = pd.DataFrame({"p": [-0.5, 0.5, 1.5]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(name="test_df", columns=(Column("p", low=0, high=1),)),
            )

        error_msg = str(exc_info.value)
        assert "1 values < 0" in error_msg
        assert "1 values > 1" in error_msg

    def test_skip_missing_column(self):
        """Don't check range for missing column."""
        df = pd.DataFrame({"a": [1, 2, 3]})
        check(
            df,
            ColumnSpec(
                name="test_df", columns=(Column("b", required=False, low=0, high=10),)
            ),
        )


class TestNotNullColumns:
    """Test the not-null rule."""

    def test_no_null_values(self):
        """No error when no nulls."""
        df = pd.DataFrame({"a": [1, 2, 3], "b": [4, 5, 6]})
        check(
            df,
            ColumnSpec(
                name="test_df",
                columns=(Column("a", nullable=False), Column("b", nullable=False)),
            ),
        )

    def test_nan_values(self):
        """Error when NaN present."""
        df = pd.DataFrame({"a": [1, np.nan, 3]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df, ColumnSpec(name="test_df", columns=(Column("a", nullable=False),))
            )

        assert "Column 'a' has 1 null values" in str(exc_info.value)

    def test_multiple_null_values(self):
        """Report count of nulls."""
        df = pd.DataFrame({"a": [1, np.nan, np.nan, 4]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df, ColumnSpec(name="test_df", columns=(Column("a", nullable=False),))
            )

        assert "Column 'a' has 2 null values" in str(exc_info.value)

    def test_none_values(self):
        """Error when None present."""
        df = pd.DataFrame({"a": [1, None, 3]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df, ColumnSpec(name="test_df", columns=(Column("a", nullable=False),))
            )

        assert "Column 'a' has 1 null values" in str(exc_info.value)

    def test_multiple_columns_with_nulls(self):
        """Report nulls in multiple columns."""
        df = pd.DataFrame({"a": [1, np.nan], "b": [None, 2]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(Column("a", nullable=False), Column("b", nullable=False)),
                ),
            )

        error_msg = str(exc_info.value)
        assert "Column 'a' has 1 null values" in error_msg
        assert "Column 'b' has 1 null values" in error_msg

    def test_skip_missing_column(self):
        """Don't check nulls for missing column."""
        df = pd.DataFrame({"a": [1, 2, 3]})
        check(
            df,
            ColumnSpec(
                name="test_df", columns=(Column("b", required=False, nullable=False),)
            ),
        )


class TestNonEmpty:
    """Test the non-empty rule."""

    def test_empty_frame_rejected(self):
        """A frame with no rows is rejected before any column rule runs."""
        df = pd.DataFrame({"a": pd.Series(dtype="int64")})

        with pytest.raises(ValidationError, match="is empty"):
            check(df, ColumnSpec(name="test_df", non_empty=True))

    def test_empty_frame_allowed_when_rule_is_off(self):
        """Without non_empty, a row-less frame with the right columns passes."""
        df = pd.DataFrame({"a": pd.Series(dtype="int64")})
        check(df, ColumnSpec(name="test_df", columns=(Column("a"),)))


class TestOrdering:
    """Test the row-wise ordering rule."""

    def test_inverted_rows_reported_with_count(self):
        """Rows where lower exceeds upper are counted and named by index."""
        df = pd.DataFrame({"start": [10, 30, 50], "end": [20, 25, 40]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="test_df", ordering=(("start", "end"),)))

        assert "2 rows have start > end (index 1, 2)" in str(exc_info.value)

    def test_inverted_rows_beyond_the_fifth_are_elided(self):
        """A long list of inverted rows names the first five index labels."""
        df = pd.DataFrame({"start": [2] * 7, "end": [1] * 7})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="test_df", ordering=(("start", "end"),)))

        assert "7 rows have start > end (index 0, 1, 2, 3, 4, ...)" in str(
            exc_info.value
        )

    def test_equal_bounds_pass(self):
        """Equal lower and upper bounds are ordered, not inverted."""
        df = pd.DataFrame({"start": [10], "end": [10]})
        check(df, ColumnSpec(name="test_df", ordering=(("start", "end"),)))

    def test_skip_missing_column(self):
        """Ordering is not checked when a bound column is absent."""
        df = pd.DataFrame({"start": [10]})
        check(df, ColumnSpec(name="test_df", ordering=(("start", "end"),)))

    def test_skip_non_numeric_column(self):
        """A non-numeric bound reports its dtype, not an ordering comparison."""
        df = pd.DataFrame({"start": ["a"], "end": [10]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(Column("start", "numeric"),),
                    ordering=(("start", "end"),),
                ),
            )

        error_msg = str(exc_info.value)
        assert "must be numeric" in error_msg
        assert "rows have" not in error_msg

    @pytest.mark.parametrize(
        "pair", [("a", "b"), ("b", "a")], ids=["faulty-lower", "faulty-upper"]
    )
    def test_type_fault_on_either_column_skips_the_pair(self, pair):
        """A column already reported is not compared, so its partner is not parsed."""
        df = pd.DataFrame({"a": ["x"], "b": ["y"]})
        spec = ColumnSpec(
            name="test_df", columns=(Column("a", "finite"),), ordering=(pair,)
        )

        with pytest.raises(ValidationError) as exc_info:
            check(df, spec)

        assert str(exc_info.value) == (
            "test_df validation failed:\n"
            "  - Column 'a' must contain finite real numbers"
        )

    def test_unparseable_column_skips_the_later_pairs_that_name_it(self):
        """A column reported by one pair is not reported again by the next."""
        df = pd.DataFrame({"a": [1], "b": ["x"], "c": ["y"]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="test_df", ordering=(("a", "b"), ("b", "c"))))

        assert str(exc_info.value) == (
            "test_df validation failed:\n  - Column 'b' has 1 non-numeric values"
        )

    def test_null_and_range_faults_do_not_skip_the_pair(self):
        """Values that are numbers are still compared, whatever else is wrong."""
        df = pd.DataFrame({"a": [np.nan, -3, 9], "b": [1, 1, 1]})
        spec = ColumnSpec(
            name="test_df",
            columns=(Column("a", "numeric", nullable=False, low=0),),
            ordering=(("a", "b"),),
        )

        with pytest.raises(ValidationError) as exc_info:
            check(df, spec)

        assert str(exc_info.value) == (
            "test_df validation failed:\n"
            "  - Column 'a' has 1 null values\n"
            "  - Column 'a': 1 values < 0\n"
            "  - 1 rows have a > b (index 2)"
        )

    def test_duplicated_ordering_only_column_is_rejected(self):
        """A column named only in ordering must still be unambiguous."""
        df = pd.DataFrame([[1, 2, 3]], columns=["a", "b", "b"])

        with pytest.raises(ValidationError, match=r"duplicate columns \['b'\]"):
            check(df, ColumnSpec(name="test_df", ordering=(("a", "b"),)))

    @pytest.mark.parametrize("spec", [GENES_PLOT, EXONS_PLOT], ids=["genes", "exons"])
    @pytest.mark.parametrize(
        ("start", "end"),
        [
            (["600"], ["1000"]),
            (["600"], [1000]),
            ([600], ["1000"]),
            (pd.Series([600], dtype=object), pd.Series([1000], dtype=object)),
        ],
        ids=["both-strings", "string-start", "string-end", "object-ints"],
    )
    def test_ordered_coordinates_pass_whatever_their_dtype(self, spec, start, end):
        """Coordinates no rule declared numeric are compared as numbers."""
        df = pd.DataFrame({"chr": [1], "start": start, "end": end, "gene_name": ["G"]})
        check(df, spec)

    @pytest.mark.parametrize(
        ("start", "end"),
        [(["600"], ["100"]), (["600"], [100]), ([600], ["100"])],
        ids=["both-strings", "string-start", "string-end"],
    )
    def test_reversed_string_coordinates_are_rejected(self, start, end):
        """A reversed pair is reported the same way whatever its dtype."""
        df = pd.DataFrame({"chr": [1], "start": start, "end": end, "gene_name": ["G"]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, GENES_PLOT)

        assert "1 rows have start > end (index 0)" in str(exc_info.value)

    def test_unparseable_coordinate_is_named_not_compared(self):
        """A value that is no number is reported by column, with no comparison."""
        df = pd.DataFrame(
            {
                "chr": [1, 1],
                "start": [100, "abc"],
                "end": [50, 900],
                "gene_name": ["G", "H"],
            }
        )

        with pytest.raises(ValidationError) as exc_info:
            check(df, GENES_PLOT)

        error_msg = str(exc_info.value)
        assert "Column 'start' has 1 non-numeric values" in error_msg
        assert "rows have" not in error_msg

    def test_null_bound_is_not_an_inversion(self):
        """A null coordinate is left to the plot tier, not reported here."""
        df = pd.DataFrame(
            {"chr": [1], "start": [100], "end": [None], "gene_name": ["G"]}
        )
        check(df, GENES_PLOT)


class TestPValueDomain:
    """Test the canonical (0, 1] p-value rule."""

    def test_pvalue_of_one_passes(self):
        """One is the closed upper bound of the p-value domain."""
        df = pd.DataFrame({"p": [1.0, 0.5]})
        check(df, ColumnSpec(name="test_df", columns=(Column("p", "pvalue"),)))

    def test_pvalue_of_zero_rejected(self):
        """Zero is excluded by the open lower bound."""
        df = pd.DataFrame({"p": [0.0, 0.5]})

        with pytest.raises(ValidationError, match=r"'p': 1 values <= 0"):
            check(df, ColumnSpec(name="test_df", columns=(Column("p", "pvalue"),)))

    def test_pvalue_above_one_rejected(self):
        """Anything above one is outside the domain."""
        df = pd.DataFrame({"p": [1.5, 0.5]})

        with pytest.raises(ValidationError, match=r"'p': 1 values > 1"):
            check(df, ColumnSpec(name="test_df", columns=(Column("p", "pvalue"),)))


class TestErrorAccumulation:
    """Test that multiple errors are accumulated and reported together."""

    def test_accumulate_multiple_errors(self):
        """All errors should be reported in single ValidationError."""
        df = pd.DataFrame(
            {
                "a": [1, 2, 3],
                "b": ["x", "y", "z"],
                "c": [0.5, 1.5, 2.5],
            }
        )

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(
                        Column("a"),
                        Column("b", "numeric"),
                        Column("c", low=0, high=1),
                        Column("d"),
                    ),
                ),
            )

        error_msg = str(exc_info.value)
        assert "Missing columns: ['d']" in error_msg
        assert "Column 'b' must be numeric" in error_msg
        assert "Column 'c': 2 values > 1" in error_msg

    def test_no_errors_accumulated(self):
        """check() succeeds when no errors."""
        df = pd.DataFrame({"a": [1, 2, 3]})
        check(
            df,
            ColumnSpec(
                name="test_df",
                columns=(Column("a", "numeric", nullable=False, low=0, high=10),),
            ),
        )


class TestCustomName:
    """Test that the spec name appears in error messages."""

    def test_custom_name_in_error(self):
        """Error message should include the spec name."""
        df = pd.DataFrame({"a": [1]})

        with pytest.raises(ValidationError) as exc_info:
            check(df, ColumnSpec(name="gwas_df", columns=(Column("b"),)))

        assert "gwas_df validation failed" in str(exc_info.value)


class TestErrorClass:
    """Test that the spec's concrete exception type is raised."""

    def test_spec_error_class_is_raised(self):
        """The raised type is spec.error_class, not the base ValidationError."""
        from pylocuszoom.exceptions import LoaderValidationError

        df = pd.DataFrame({"a": [1]})

        with pytest.raises(LoaderValidationError):
            check(
                df,
                ColumnSpec(
                    name="test_df",
                    columns=(Column("b"),),
                    error_class=LoaderValidationError,
                ),
            )


class TestErrorPathCoverage:
    """Test error message content for validation failures.

    These tests ensure validation errors provide actionable information
    for debugging. Error messages should include context needed to fix
    the issue without additional investigation.
    """

    def test_missing_columns_error_shows_available(self):
        """Error message should list both missing and available columns."""
        df = pd.DataFrame({"a": [1], "b": [2]})

        with pytest.raises(ValidationError, match=r"Available.*\['a', 'b'\]"):
            check(df, ColumnSpec(name="test", columns=(Column("x"), Column("y"))))

    def test_non_numeric_column_shows_dtype(self):
        """Non-numeric column error should show actual dtype."""
        df = pd.DataFrame({"val": ["a", "b", "c"]})

        with pytest.raises(ValidationError, match=r"must be numeric, got (object|str)"):
            check(df, ColumnSpec(name="test", columns=(Column("val", "numeric"),)))

    def test_range_out_of_bounds_shows_count(self):
        """Out-of-range error should report count and bound violated."""
        df = pd.DataFrame({"pval": [0.1, -0.5, 1.5]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(name="test", columns=(Column("pval", low=0, high=1),)),
            )

        error_msg = str(exc_info.value)
        assert "1 values < 0" in error_msg
        assert "1 values > 1" in error_msg

    def test_error_includes_dataframe_name(self):
        """Error header should include DataFrame name for context."""
        df = pd.DataFrame({"x": [1]})

        with pytest.raises(ValidationError, match=r"GWAS DataFrame validation failed"):
            check(df, ColumnSpec(name="GWAS DataFrame", columns=(Column("pos"),)))

    def test_multiple_errors_all_reported(self):
        """All validation errors should be accumulated and reported."""
        df = pd.DataFrame(
            {
                "numeric_col": [1, 2, 3],
                "string_col": ["a", "b", "c"],
                "range_col": [0.5, 1.5, 2.5],
            }
        )

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(
                    name="test",
                    columns=(
                        Column("missing_col"),
                        Column("string_col", "numeric"),
                        Column("range_col", high=1),
                    ),
                ),
            )

        error_msg = str(exc_info.value)
        assert "Missing columns: ['missing_col']" in error_msg
        assert "Column 'string_col' must be numeric" in error_msg
        assert "2 values > 1" in error_msg

    def test_null_check_reports_exact_count(self):
        """Null check should report exact count of nulls."""
        df = pd.DataFrame({"val": [1, np.nan, np.nan, np.nan, 5]})

        with pytest.raises(ValidationError, match=r"has 3 null values"):
            check(df, ColumnSpec(name="test", columns=(Column("val", nullable=False),)))

    def test_error_message_formatted_as_list(self):
        """Error message should format issues as readable list."""
        df = pd.DataFrame({"a": ["x"]})

        with pytest.raises(ValidationError) as exc_info:
            check(
                df,
                ColumnSpec(name="test", columns=(Column("b"), Column("a", "numeric"))),
            )

        error_msg = str(exc_info.value)
        assert "  - Missing columns:" in error_msg
        assert "  - Column 'a' must be numeric" in error_msg


# =============================================================================
# Property-Based Tests (Hypothesis)
# =============================================================================


class TestValidationProperties:
    """Property-based tests for DataFrame validation."""

    @given(gwas_dataframes(min_snps=1, max_snps=50))
    def test_valid_gwas_df_passes_validation(self, df):
        """Valid GWAS DataFrames should always pass validation."""
        check(
            df,
            ColumnSpec(
                name="gwas_df",
                columns=(
                    Column("rs"),
                    Column("chr"),
                    Column("pos", "numeric"),
                    Column("p_value", "numeric"),
                ),
            ),
        )

    @given(gwas_dataframes(min_snps=1, max_snps=50))
    def test_dropping_required_column_fails(self, df):
        """Dropping any required column should fail validation."""
        required = ("rs", "chr", "pos", "p_value")
        spec = ColumnSpec(name="test", columns=tuple(map(Column, required)))
        for col in required:
            invalid_df = df.drop(columns=[col])
            with pytest.raises(ValidationError):
                check(invalid_df, spec)


class TestRangeValidationProperties:
    """Property tests for range validation."""

    @given(pvalues(allow_zero=False, allow_one=True))
    def test_valid_pvalue_in_range(self, p):
        """Valid p-values should pass range check for (0, 1]."""
        df = pd.DataFrame({"p": [p]})
        check(df, ColumnSpec(name="test", columns=(Column("p", "pvalue"),)))

    @given(pvalues_invalid().filter(lambda p: not np.isnan(p)))
    def test_invalid_pvalue_detected(self, p):
        """Invalid p-values should fail range validation."""
        df = pd.DataFrame({"p": [p]})
        with pytest.raises(ValidationError):
            check(df, ColumnSpec(name="test", columns=(Column("p", "pvalue"),)))


class TestValidateGwasDf:
    """Tests for the plot-time GWAS contract."""

    def test_valid_gwas_passes(self):
        """Valid GWAS DataFrame passes."""
        df = pd.DataFrame({"pos": [1000], "p_value": [0.01]})
        check(df, gwas_plot_spec())  # Should not raise

    def test_custom_column_names(self):
        """Custom column names work."""
        df = pd.DataFrame({"pos": [1000], "pval": [0.01]})
        check(df, gwas_plot_spec(pos_col="pos", p_col="pval"))  # Should not raise

    def test_missing_position_raises(self):
        """Missing position column raises error."""
        df = pd.DataFrame({"p_value": [0.01]})

        with pytest.raises(ValidationError):
            check(df, gwas_plot_spec())

    def test_with_rs_col(self):
        """Including rs_col validates that column too."""
        df = pd.DataFrame({"pos": [1000], "p_value": [0.01], "rs": ["rs123"]})
        check(df, gwas_plot_spec(rs_col="rs"))  # Should not raise

    def test_missing_rs_col_when_required(self):
        """Missing rs_col when specified raises error."""
        df = pd.DataFrame({"pos": [1000], "p_value": [0.01]})

        with pytest.raises(ValidationError):
            check(df, gwas_plot_spec(rs_col="rs"))


class TestValidateGenesDf:
    """Tests for the plot-time gene-annotation contract."""

    def test_valid_genes_passes(self):
        """Valid genes DataFrame passes."""
        df = pd.DataFrame(
            {
                "chr": ["1"],
                "start": [1000],
                "end": [2000],
                "gene_name": ["BRCA1"],
            }
        )
        check(df, GENES_PLOT)  # Should not raise

    def test_missing_column_raises(self):
        """Missing required column raises error."""
        df = pd.DataFrame(
            {
                "chr": ["1"],
                "start": [1000],
                # Missing "end" and "gene_name"
            }
        )

        with pytest.raises(ValidationError):
            check(df, GENES_PLOT)
