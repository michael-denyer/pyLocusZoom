"""Tests for utility functions in pylocuszoom.utils."""

from pathlib import Path
from unittest.mock import MagicMock

import pandas as pd
import pytest
from hypothesis import given
from hypothesis import strategies as st

from pylocuszoom.exceptions import ValidationError
from pylocuszoom.utils import (
    filter_by_region,
    is_spark_dataframe,
    normalize_chrom,
    normalize_chrom_series,
    to_pandas,
)


class TestFilterByRegion:
    """Test filter_by_region() function."""

    # Basic position filtering

    def test_basic_position_filtering(self):
        """Filter returns only rows within position bounds."""
        df = pd.DataFrame(
            {"chr": 1, "pos": [1000, 2000, 3000, 4000], "value": [1, 2, 3, 4]}
        )
        result = filter_by_region(df, region=(1, 1500, 3500), pos_col="pos")

        assert len(result) == 2
        assert list(result["pos"]) == [2000, 3000]

    def test_inclusive_bounds(self):
        """Position bounds are inclusive (>= start, <= end)."""
        df = pd.DataFrame(
            {"chr": 1, "pos": [1000, 2000, 3000, 4000], "value": [1, 2, 3, 4]}
        )
        result = filter_by_region(df, region=(1, 2000, 3000), pos_col="pos")

        # Both boundary values should be included
        assert len(result) == 2
        assert list(result["pos"]) == [2000, 3000]

    # Chromosome column handling

    def test_missing_chromosome_column_raises(self):
        """A frame without the named chromosome column is an input error."""
        df = pd.DataFrame({"pos": [1000, 2000, 3000], "value": [1, 2, 3]})

        with pytest.raises(ValidationError, match="'chr'.*chrom_col=None"):
            filter_by_region(df, region=(1, 1500, 2500), pos_col="pos")

    def test_chrom_col_none_filters_by_position_only(self):
        """chrom_col=None is the explicit opt-in to position-only selection."""
        df = pd.DataFrame({"pos": [1000, 2000, 3000], "chr": [1, 2, 3]})

        result = filter_by_region(df, region=(1, 1500, 2500), chrom_col=None)

        assert result["pos"].tolist() == [2000]

    def test_chromosome_filtering_with_column_present(self):
        """When chrom_col exists, filter by both chromosome and position."""
        df = pd.DataFrame(
            {
                "chr": [1, 1, 2, 2],
                "pos": [1000, 2000, 1000, 2000],
                "value": [1, 2, 3, 4],
            }
        )
        result = filter_by_region(df, region=(1, 500, 2500), pos_col="pos")

        # Should only return chromosome 1 rows
        assert len(result) == 2
        assert list(result["chr"]) == [1, 1]

    # Chromosome type coercion (int vs str, chr prefix)

    def test_chromosome_type_coercion_int_to_str(self):
        """Region chrom=1 (int) matches df['chrom']='1' (str)."""
        df = pd.DataFrame({"chr": ["1", "1", "2"], "pos": [1000, 2000, 1000]})
        result = filter_by_region(df, region=(1, 500, 2500), pos_col="pos")

        assert len(result) == 2

    def test_chromosome_type_coercion_str_to_int(self):
        """Region chrom='1' (str) matches df['chrom']=1 (int)."""
        df = pd.DataFrame({"chr": [1, 1, 2], "pos": [1000, 2000, 1000]})
        result = filter_by_region(df, region=("1", 500, 2500), pos_col="pos")

        assert len(result) == 2

    def test_chromosome_chr_prefix_in_region(self):
        """Region chrom='chr1' matches df['chrom']='1' or df['chrom']=1."""
        df = pd.DataFrame({"chr": [1, 1, 2], "pos": [1000, 2000, 1000]})
        result = filter_by_region(df, region=("chr1", 500, 2500), pos_col="pos")

        assert len(result) == 2

    def test_chromosome_chr_prefix_in_dataframe(self):
        """Region chrom=1 matches df['chrom']='chr1'."""
        df = pd.DataFrame({"chr": ["chr1", "chr1", "chr2"], "pos": [1000, 2000, 1000]})
        result = filter_by_region(df, region=(1, 500, 2500), pos_col="pos")

        assert len(result) == 2

    def test_chromosome_x_matching(self):
        """Chromosome X matching works across type variations."""
        df = pd.DataFrame({"chr": ["X", "X", "1"], "pos": [1000, 2000, 1000]})
        result = filter_by_region(df, region=("chrX", 500, 2500), pos_col="pos")

        assert len(result) == 2

    # Empty result handling

    def test_empty_result_region_outside_data_range(self):
        """Region outside data range returns empty DataFrame (not error)."""
        df = pd.DataFrame({"chr": 1, "pos": [1000, 2000, 3000], "value": [1, 2, 3]})
        result = filter_by_region(df, region=(1, 5000, 6000), pos_col="pos")

        assert len(result) == 0
        assert isinstance(result, pd.DataFrame)
        assert list(result.columns) == ["chr", "pos", "value"]

    def test_empty_result_wrong_chromosome(self):
        """Wrong chromosome returns empty DataFrame."""
        df = pd.DataFrame({"chr": [1, 1, 1], "pos": [1000, 2000, 3000]})
        result = filter_by_region(df, region=(2, 500, 3500), pos_col="pos")

        assert len(result) == 0
        assert isinstance(result, pd.DataFrame)

    # Returns copy, not view

    def test_returns_copy_not_view(self):
        """Modifying result does not affect original DataFrame."""
        df = pd.DataFrame({"chr": 1, "pos": [1000, 2000, 3000], "value": [1, 2, 3]})
        result = filter_by_region(df, region=(1, 500, 2500), pos_col="pos")

        # Modify the result
        result.loc[result.index[0], "value"] = 999

        # Original should be unchanged
        assert df["value"].iloc[0] == 1
        assert df["value"].iloc[1] == 2

    # Missing position column

    def test_missing_position_column_raises_validation_error(self):
        """Missing position column raises ValidationError with helpful message."""
        df = pd.DataFrame({"wrong_col": [1000, 2000], "value": [1, 2]})

        with pytest.raises(ValidationError) as exc_info:
            filter_by_region(df, region=(1, 500, 2500), pos_col="pos")

        error_msg = str(exc_info.value)
        assert "pos" in error_msg
        assert "wrong_col" in error_msg or "Available" in error_msg

    # Custom column names

    def test_custom_column_names(self):
        """Custom chrom_col and pos_col parameters work."""
        df = pd.DataFrame(
            {
                "chromosome": [1, 1, 2],
                "position": [1000, 2000, 1000],
                "value": [1, 2, 3],
            }
        )
        result = filter_by_region(
            df,
            region=(1, 500, 2500),
            chrom_col="chromosome",
            pos_col="position",
        )

        assert len(result) == 2
        assert list(result["chromosome"]) == [1, 1]


class TestIsSparkDataFrame:
    """Tests for is_spark_dataframe function."""

    def test_pandas_dataframe_returns_false(self):
        """pandas DataFrame returns False."""
        df = pd.DataFrame({"a": [1, 2, 3]})
        assert is_spark_dataframe(df) is False

    def test_dict_returns_false(self):
        """Dictionary returns False."""
        assert is_spark_dataframe({"a": 1}) is False

    def test_list_returns_false(self):
        """List returns False."""
        assert is_spark_dataframe([1, 2, 3]) is False

    def test_mock_spark_dataframe_returns_true(self):
        """Mock PySpark DataFrame returns True."""
        mock_df = MagicMock()
        mock_df.__class__.__name__ = "DataFrame"
        mock_df.__class__.__module__ = "pyspark.sql.dataframe"

        assert is_spark_dataframe(mock_df) is True


class TestToPandas:
    """Tests for to_pandas function."""

    def test_pandas_dataframe_passthrough(self):
        """pandas DataFrame is returned as-is."""
        df = pd.DataFrame({"a": [1, 2, 3]})
        result = to_pandas(df)
        assert result is df  # Same object

    def test_unsupported_type_raises_error(self):
        """Unsupported type raises TypeError."""
        with pytest.raises(ValidationError, match="Unsupported DataFrame type"):
            to_pandas([1, 2, 3])

    def test_object_with_only_to_pandas_is_rejected(self):
        """The contract is pandas or Spark, so a bare to_pandas() is not enough."""
        mock_obj = MagicMock()
        del mock_obj.toPandas
        mock_obj.__class__.__name__ = "CustomDataFrame"
        mock_obj.__class__.__module__ = "custom"

        with pytest.raises(ValidationError, match="Unsupported DataFrame type"):
            to_pandas(mock_obj)

    def test_object_with_toPandas_method(self):
        """Object with toPandas() method (Spark-style) uses that method."""
        expected = pd.DataFrame({"a": [1, 2, 3]})
        mock_obj = MagicMock()
        # Remove to_pandas but have toPandas
        del mock_obj.to_pandas
        mock_obj.toPandas.return_value = expected
        mock_obj.__class__.__name__ = "CustomDataFrame"
        mock_obj.__class__.__module__ = "custom"

        result = to_pandas(mock_obj)
        assert result.equals(expected)
        mock_obj.toPandas.assert_called_once()


class TestNormalizeChrom:
    """Tests for normalize_chrom function."""

    def test_integer_input(self):
        """Integer chromosome returns string."""
        assert normalize_chrom(1) == "1"
        assert normalize_chrom(22) == "22"

    def test_string_without_prefix(self):
        """String without chr prefix returns unchanged."""
        assert normalize_chrom("1") == "1"
        assert normalize_chrom("X") == "X"

    def test_string_with_prefix(self):
        """String with chr prefix has it removed."""
        assert normalize_chrom("chr1") == "1"
        assert normalize_chrom("chrX") == "X"

    def test_prefix_is_stripped_in_any_case_and_only_as_a_prefix(self):
        """``Chr1`` is chromosome 1; a later "chr" belongs to the name."""
        assert normalize_chrom("Chr1") == "1"
        assert normalize_chrom("CHRX") == "X"
        assert normalize_chrom("chrUn_chr5") == "Un_chr5"


class TestNormalizeChromSeries:
    """Tests for the frame-level normalize_chrom_series."""

    def test_mixed_dtypes_and_prefixes(self):
        """Integers, bare strings and chr-prefixed strings all normalise."""
        result = normalize_chrom_series(pd.Series([1, "2", "chr3", "chrX"]))

        assert result.tolist() == ["1", "2", "3", "X"]

    def test_matches_the_scalar_form(self):
        """The Series form agrees with normalize_chrom element by element."""
        values = [1, 22, "X", "chr1", "chrMT"]

        assert normalize_chrom_series(pd.Series(values)).tolist() == [
            normalize_chrom(v) for v in values
        ]

    def test_empty_series_stays_empty(self):
        """An empty column normalises without raising."""
        assert normalize_chrom_series(pd.Series([], dtype=object)).empty

    def test_prefix_is_stripped_in_any_case_and_only_as_a_prefix(self):
        """The column form follows the scalar form's prefix rule."""
        result = normalize_chrom_series(pd.Series(["Chr1", "CHRX", "chrUn_chr5"]))

        assert result.tolist() == ["1", "X", "Un_chr5"]

    def test_float_column_reads_as_integer_names(self):
        """pandas reads a chromosome column holding a NaN as float: 1.0 is "1"."""
        result = normalize_chrom_series(pd.Series([1.0, 22.0, float("nan")]))

        assert result.tolist()[:2] == ["1", "22"]


class TestPlatformCacheBase:
    """One cache root for recombination maps and Ensembl annotations."""

    def test_windows_uses_localappdata(self, tmp_path, monkeypatch):
        from pylocuszoom.utils import _platform_cache_base

        monkeypatch.setattr("sys.platform", "win32")
        monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))

        assert _platform_cache_base() == tmp_path / "pylocuszoom"

    def test_windows_falls_back_to_appdata_local(self, tmp_path, monkeypatch):
        """An unset LOCALAPPDATA still resolves to the conventional location.

        Falling back to the profile root would drop a non-hidden cache directory
        there, and would not match the %LOCALAPPDATA% default it stands in for.
        """
        from pylocuszoom.utils import _platform_cache_base

        monkeypatch.setattr("sys.platform", "win32")
        monkeypatch.delenv("LOCALAPPDATA", raising=False)
        monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))

        assert _platform_cache_base() == tmp_path / "AppData" / "Local" / "pylocuszoom"

    def test_windows_ignores_dbfs_and_xdg(self, tmp_path, monkeypatch):
        """The Windows branch short-circuits before the Databricks and XDG checks."""
        from pylocuszoom.utils import _platform_cache_base

        monkeypatch.setattr("sys.platform", "win32")
        monkeypatch.setenv("LOCALAPPDATA", str(tmp_path))
        monkeypatch.setenv("XDG_CACHE_HOME", "/xdg")
        monkeypatch.setattr("os.path.exists", lambda p: p == "/dbfs")

        assert _platform_cache_base() == tmp_path / "pylocuszoom"

    def test_databricks_beats_xdg(self, monkeypatch):
        """/dbfs wins over XDG_CACHE_HOME on Linux."""
        from pylocuszoom.utils import _platform_cache_base

        monkeypatch.setattr("sys.platform", "linux")
        monkeypatch.setenv("XDG_CACHE_HOME", "/xdg")
        monkeypatch.setattr("os.path.exists", lambda p: p == "/dbfs")

        assert _platform_cache_base() == Path("/dbfs/FileStore/reference_data")

    def test_empty_xdg_is_treated_as_unset(self, tmp_path, monkeypatch):
        """An empty XDG_CACHE_HOME must not resolve to a relative path."""
        from pylocuszoom.utils import _platform_cache_base

        monkeypatch.delenv("PYLOCUSZOOM_CACHE_DIR", raising=False)
        monkeypatch.setattr("sys.platform", "linux")
        monkeypatch.setattr("os.path.exists", lambda _: False)
        monkeypatch.setenv("XDG_CACHE_HOME", "")
        monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))

        assert _platform_cache_base() == tmp_path / ".cache" / "pylocuszoom"

    def test_env_override_beats_databricks_and_platform_defaults(
        self, tmp_path, monkeypatch
    ):
        """PYLOCUSZOOM_CACHE_DIR overrides Databricks /dbfs and platform defaults."""
        from pylocuszoom.utils import _platform_cache_base

        custom = tmp_path / "private_cache"
        monkeypatch.setenv("PYLOCUSZOOM_CACHE_DIR", str(custom))
        monkeypatch.setattr("sys.platform", "linux")
        monkeypatch.setattr("os.path.exists", lambda p: p == "/dbfs")
        monkeypatch.setenv("XDG_CACHE_HOME", "/xdg")

        assert _platform_cache_base() == custom

    def test_empty_env_override_falls_back_to_platform_default(
        self, tmp_path, monkeypatch
    ):
        """An empty PYLOCUSZOOM_CACHE_DIR is treated as unset."""
        from pylocuszoom.utils import _platform_cache_base

        monkeypatch.setenv("PYLOCUSZOOM_CACHE_DIR", "")
        monkeypatch.setattr("sys.platform", "linux")
        monkeypatch.setattr("os.path.exists", lambda _: False)
        monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))

        assert _platform_cache_base() == tmp_path / "pylocuszoom"


_chrom_names = st.sampled_from(["1", "2", "10", "X", "MT", "A1"])


@st.composite
def _chrom_spellings(draw, name):
    """One spelling of ``name`` a user's frame or argument might carry."""
    spellings = [name, f"chr{name}", f"Chr{name}", f"CHR{name}"]
    if name.isdigit():
        spellings.append(int(name))
    return draw(st.sampled_from(spellings))


class TestChromNormalizationProperties:
    """A chromosome compares equal however it is spelled."""

    @given(st.lists(_chrom_names.flatmap(_chrom_spellings), min_size=1))
    def test_series_agrees_with_scalar(self, chroms):
        expected = [normalize_chrom(c) for c in chroms]

        assert normalize_chrom_series(pd.Series(chroms)).tolist() == expected

    @given(
        st.lists(st.integers(min_value=1, max_value=40) | st.none(), min_size=1).filter(
            lambda xs: any(x is not None for x in xs)
        )
    )
    def test_integral_float_column_agrees_with_ints(self, chroms):
        """pandas reads an integer column with a gap as float."""
        column = pd.Series(chroms, dtype="float64")

        result = normalize_chrom_series(column)

        for chrom, normalized in zip(chroms, result):
            if chrom is not None:
                assert normalized == normalize_chrom(chrom)

    @given(_chrom_names.flatmap(_chrom_spellings))
    def test_normalizing_twice_changes_nothing(self, chrom):
        once = normalize_chrom(chrom)

        assert normalize_chrom(once) == once


@pytest.mark.parametrize(
    "value", ["100", 100.75, float("inf"), pd.NA, True, 2**63, 1 + 2j]
)
def test_filter_by_region_rejects_invalid_positions_before_comparison(value):
    frame = pd.DataFrame({"chr": [1], "BP": [value]})
    with pytest.raises(ValidationError, match="BP"):
        filter_by_region(frame, region=(1, 1, 200), pos_col="BP")


def test_filter_by_region_normalizes_integral_floats_only_on_the_copy():
    frame = pd.DataFrame({"chr": [1, 1], "BP": [100.0, 200.0]}, index=[2, 2])
    result = filter_by_region(frame, region=(1, 100, 100), pos_col="BP")
    assert result["BP"].tolist() == [100]
    assert pd.api.types.is_integer_dtype(result["BP"])
    assert pd.api.types.is_float_dtype(frame["BP"])


class TestFilterByRegionProperties:
    """Region selection keeps exactly the rows inside the region."""

    @given(
        _chrom_names,
        st.lists(
            st.tuples(_chrom_names, st.integers(min_value=1, max_value=10_000)),
            min_size=1,
        ),
        st.integers(min_value=1, max_value=10_000),
        st.integers(min_value=0, max_value=10_000),
        st.data(),
    )
    def test_keeps_exactly_the_rows_in_the_region(
        self, target, rows, start, width, data
    ):
        end = start + width
        df = pd.DataFrame(
            {
                "chr": [data.draw(_chrom_spellings(name)) for name, _ in rows],
                "pos": [pos for _, pos in rows],
            }
        )
        query = data.draw(_chrom_spellings(target))

        kept = filter_by_region(df, region=(query, start, end))

        inside = [name == target and start <= pos <= end for name, pos in rows]
        assert kept.index.tolist() == [i for i, hit in enumerate(inside) if hit]
