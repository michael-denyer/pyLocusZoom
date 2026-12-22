"""Recombination maps: loading, region lookup, liftover and why a lookup fails."""

from pathlib import Path
from unittest.mock import Mock, patch

import pandas as pd
import pytest

from pylocuszoom._liftover import InMemoryLifter
from pylocuszoom.colors import RECOMB_COLOR
from pylocuszoom.exceptions import (
    DataDownloadError,
    PyLocusZoomError,
    RecombinationMapNotFound,
    ValidationError,
)
from pylocuszoom.genome_build import GENOME_BUILDS
from pylocuszoom.recombination import (
    _lift_map,
    get_default_data_dir,
    get_recombination_rate_for_region,
    load_recombination_map,
)
from tests.conftest import write_canine_map_set

NAN = float("nan")


class TestGetDefaultDataDir:
    """Tests for get_default_data_dir function."""

    def test_returns_path_object(self):
        """Should return a Path object."""
        result = get_default_data_dir()
        assert isinstance(result, Path)

    def test_path_ends_with_recombination_maps(self):
        """Path should end with recombination_maps directory."""
        result = get_default_data_dir()
        assert result.name == "recombination_maps"

    @patch.dict("os.environ", {"DATABRICKS_RUNTIME_VERSION": "12.2"})
    @patch("os.path.exists")
    def test_uses_dbfs_on_databricks(self, mock_exists):
        """Should use /dbfs path when on Databricks."""
        mock_exists.return_value = True
        result = get_default_data_dir()
        assert "/dbfs" in str(result)


class TestRecombColor:
    """Tests for recombination color constant."""

    def test_uses_correct_color(self):
        """Should use the defined recombination color."""
        assert RECOMB_COLOR == "#7FCDFF"  # Light blue


class TestLoadRecombinationMap:
    """Tests for load_recombination_map function."""

    def test_raises_for_missing_file(self, tmp_path):
        """Should raise FileNotFoundError when map file doesn't exist."""
        with pytest.raises(FileNotFoundError, match="Recombination map not found"):
            load_recombination_map(chrom=1, data_dir=str(tmp_path))

    def test_missing_map_names_the_function_that_downloads_it(self, tmp_path):
        """The remedy in the message has to be a function that exists."""
        with pytest.raises(FileNotFoundError, match=r"ensure_recomb_maps\(species="):
            load_recombination_map(1, species="canine", data_dir=str(tmp_path))

    def test_missing_map_for_a_species_without_maps_says_so(self, tmp_path):
        """A species with no built-in source is told to supply its own maps."""
        with pytest.raises(FileNotFoundError, match="no built-in recombination maps"):
            load_recombination_map(1, species="feline", data_dir=str(tmp_path))

    @pytest.mark.parametrize("species", ["human", "feline", None])
    def test_managed_canine_cache_is_unavailable_to_other_species(
        self, cache_home, species
    ):
        maps = cache_home / "recombination_maps"
        maps.mkdir(parents=True)
        (maps / "chr1_recomb.tsv").write_text("pos\trate\n100\t123\n200\t0\n")

        assert load_recombination_map(1, species="dog").at[0, "rate"] == 123
        with pytest.raises(
            RecombinationMapNotFound, match="no built-in recombination maps"
        ):
            load_recombination_map(1, species=species)
        assert (
            load_recombination_map(1, species=species, data_dir=maps).at[0, "rate"]
            == 123
        )

    def test_loads_valid_map_file(self, tmp_path):
        """Should load and parse valid recombination map file."""
        # Create test file
        map_content = "chr\tpos\trate\tcM\n1\t1000\t0.5\t0.001\n1\t5000\t1.2\t0.005\n"
        map_file = tmp_path / "chr1_recomb.tsv"
        map_file.write_text(map_content)

        result = load_recombination_map(chrom=1, data_dir=str(tmp_path))

        assert len(result) == 2
        assert "pos" in result.columns
        assert "rate" in result.columns
        assert result["pos"].iloc[0] == 1000
        assert result["rate"].iloc[0] == 0.5

    @pytest.mark.parametrize("chrom", ["chr1", "Chr1", "CHR1"])
    def test_handles_chr_prefix_in_argument(self, tmp_path, chrom):
        """Should handle 'chr' prefix in chromosome argument."""
        map_content = "chr\tpos\trate\tcM\n1\t1000\t0.5\t0.001\n"
        map_file = tmp_path / "chr1_recomb.tsv"
        map_file.write_text(map_content)

        result = load_recombination_map(chrom=chrom, data_dir=str(tmp_path))
        assert len(result) == 1

    def test_non_numeric_values_produce_warning(self, tmp_path, warning_records):
        """Non-numeric values in pos/rate should produce a warning."""
        map_content = "chr\tpos\trate\tcM\n1\t1000\t0.5\t0.001\n1\tBAD\t1.2\t0.005\n"
        (tmp_path / "chr1_recomb.tsv").write_text(map_content)

        result = load_recombination_map(chrom=1, data_dir=str(tmp_path))

        # Only valid row should remain
        assert len(result) == 1
        assert result["pos"].iloc[0] == 1000
        assert any(
            "non-numeric or non-finite values" in record and "chr1" in record
            for record in warning_records
        )

    @pytest.mark.parametrize(
        "bad_chrom",
        ["../etc/passwd", "1/2", "1\\2", "1..2", "", "chr", "1\x00"],
    )
    def test_rejects_path_traversal_chromosome(self, tmp_path, bad_chrom):
        """Chromosome identifiers containing path separators or '..' are rejected."""
        with pytest.raises(ValidationError, match="Invalid chromosome"):
            load_recombination_map(chrom=bad_chrom, data_dir=str(tmp_path))

    @pytest.mark.parametrize(
        "error",
        [
            RuntimeError("Symlink loop from Python 3.11/3.12"),
            OSError("Too many levels of symbolic links"),
        ],
    )
    def test_resolve_failure_in_map_path_is_a_download_error(
        self, tmp_path, monkeypatch, error
    ):
        """Path.resolve RuntimeError/OSError (e.g. symlink loops) raises DataDownloadError."""

        def fail_resolve(self, *args, **kwargs):
            raise error

        monkeypatch.setattr(Path, "resolve", fail_resolve)

        with pytest.raises(DataDownloadError, match="Could not resolve"):
            load_recombination_map(chrom=1, data_dir=str(tmp_path))


class TestGetRecombinationRateForRegion:
    """Tests for get_recombination_rate_for_region function."""

    def test_keeps_the_region_and_the_rows_that_bracket_it(self, tmp_path):
        """The row before the region holds its left-edge rate; the row after closes it."""
        # Create test file with data spanning 1000-10000
        map_content = (
            "chr\tpos\trate\tcM\n"
            "1\t1000\t0.5\t0.001\n"
            "1\t3000\t1.2\t0.003\n"
            "1\t5000\t2.0\t0.005\n"
            "1\t7000\t1.5\t0.007\n"
            "1\t10000\t0.8\t0.010\n"
        )
        map_file = tmp_path / "chr1_recomb.tsv"
        map_file.write_text(map_content)

        result = get_recombination_rate_for_region(
            chrom=1, start=2000, end=6000, data_dir=str(tmp_path)
        )

        assert list(result["pos"]) == [1000, 3000, 5000, 7000]

    def test_an_edge_on_a_map_row_is_bracketed_by_that_row(self, tmp_path):
        """A row at an edge holds the rate there, so no row beyond it is needed."""
        (tmp_path / "chr1_recomb.tsv").write_text(
            "chr\tpos\trate\tcM\n"
            "1\t1000\t0.5\t0.001\n"
            "1\t3000\t1.2\t0.003\n"
            "1\t5000\t2.0\t0.005\n"
            "1\t7000\t1.5\t0.007\n"
            "1\t10000\t0.8\t0.010\n"
        )

        result = get_recombination_rate_for_region(
            chrom=1, start=3000, end=7000, data_dir=str(tmp_path)
        )

        assert list(result["pos"]) == [3000, 5000, 7000]

    def test_returns_only_pos_and_rate_columns(self, tmp_path):
        """Should return DataFrame with only pos and rate columns."""
        map_content = "chr\tpos\trate\tcM\n1\t1000\t0.5\t0.001\n"
        map_file = tmp_path / "chr1_recomb.tsv"
        map_file.write_text(map_content)

        result = get_recombination_rate_for_region(
            chrom=1, start=0, end=2000, data_dir=str(tmp_path)
        )

        assert list(result.columns) == ["pos", "rate"]


class TestRegionLookupFailures:
    """Every reason there is no frame is a typed error, and none of them warns."""

    @staticmethod
    def _failing_download(exc):
        return patch(
            "pylocuszoom.recombination.stream_file",
            Mock(side_effect=exc),
        )

    def test_a_download_failure_carries_its_cause(self, cache_home):
        with (
            self._failing_download(DataDownloadError("Network error")),
            pytest.raises(DataDownloadError, match="Network error"),
        ):
            get_recombination_rate_for_region(1, 1_000_000, 2_000_000, species="canine")

    def test_an_unwritable_cache_is_a_download_error_not_an_os_error(
        self, tmp_path, monkeypatch
    ):
        blocker = tmp_path / "not_a_directory"
        blocker.write_text("")
        monkeypatch.setenv("XDG_CACHE_HOME", str(blocker / "cache"))

        with (
            self._failing_download(AssertionError("must not download")),
            pytest.raises(DataDownloadError, match="Could not write"),
        ):
            get_recombination_rate_for_region(1, 1_000_000, 2_000_000, species="canine")

    def test_a_species_with_no_built_in_maps_says_so(self):
        with pytest.raises(RecombinationMapNotFound, match="'human'"):
            get_recombination_rate_for_region(1, 1_000_000, 2_000_000, species="human")

    def test_a_chromosome_the_map_set_does_not_cover_is_its_own_error(self, tmp_path):
        with pytest.raises(RecombinationMapNotFound, match="chr41"):
            get_recombination_rate_for_region(
                41, 1_000_000, 2_000_000, species="canine", data_dir=str(tmp_path)
            )

    def test_a_missing_map_is_still_a_file_not_found_error(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_recombination_map(1, data_dir=str(tmp_path))

    def test_no_failure_warns(self, cache_home, recwarn):
        """The caller renders one skip policy; this layer only raises."""
        with (
            self._failing_download(DataDownloadError("Network error")),
            pytest.raises(PyLocusZoomError),
        ):
            get_recombination_rate_for_region(1, 1_000_000, 2_000_000, species="canine")

        assert list(recwarn) == []


@pytest.mark.parametrize("species", [None, "canine", "human"])
def test_custom_maps_are_read_only_and_need_no_complete_bundle(
    tmp_path, monkeypatch, species
):
    (tmp_path / "chr1_recomb.tsv").write_text("chr\tpos\trate\tcM\n1\t150\t42\t0.1\n")
    (tmp_path / "notes.txt").write_text("caller data")

    def unexpected_download(*args, **kwargs):
        raise AssertionError("custom maps must not download")

    monkeypatch.setattr("pylocuszoom.recombination.stream_file", unexpected_download)
    before = {path.name: path.read_bytes() for path in tmp_path.iterdir()}
    frame = get_recombination_rate_for_region(
        1, 100, 200, species=species, data_dir=str(tmp_path)
    )
    assert frame["rate"].tolist() == [42]
    assert {path.name: path.read_bytes() for path in tmp_path.iterdir()} == before


def test_custom_maps_are_already_in_the_requested_build(tmp_path, monkeypatch):
    (tmp_path / "chr1_recomb.tsv").write_text("chr\tpos\trate\tcM\n1\t150\t42\t0.1\n")

    def unexpected_liftover(*args, **kwargs):
        raise AssertionError("custom map coordinates must not be reinterpreted")

    monkeypatch.setattr("pylocuszoom.recombination.chain_lifter", unexpected_liftover)
    frame = get_recombination_rate_for_region(
        1, 100, 200, data_dir=str(tmp_path), genome_build="canfam4"
    )
    assert frame["pos"].tolist() == [150]


def test_managed_maps_do_not_silently_use_an_unsupported_build(cache_home):
    write_canine_map_set(
        cache_home / "recombination_maps", "chr\tpos\trate\tcM\n1\t150\t1\t0.1\n"
    )
    with pytest.raises(ValidationError, match="unknown-build"):
        get_recombination_rate_for_region(1, 100, 200, genome_build="unknown-build")


def test_managed_maps_use_their_known_liftover_chain(cache_home, monkeypatch):
    write_canine_map_set(
        cache_home / "recombination_maps", "chr\tpos\trate\tcM\n1\t150\t1\t0.1\n"
    )

    def registered_chain(source, target):
        assert (source.key, target.key) == ("canfam3", "canfam4")
        return InMemoryLifter({("chr1", 149): 249})

    monkeypatch.setattr("pylocuszoom.recombination.chain_lifter", registered_chain)
    frame = get_recombination_rate_for_region(1, 200, 300, genome_build="canfam4")
    assert frame["pos"].tolist() == [250]


class TestLiftoverChainFailures:
    """A chain that cannot be fetched or read fails the lookup like a map does."""

    CHAIN = "chain 1000 chr1 5000 + 0 1000 chr1 5000 + 100 1100 1\n1000\n\n"

    @pytest.fixture
    def chain_dir(self, cache_home):
        """Install managed canfam3 maps and return the (not yet created) chain dir."""
        write_canine_map_set(
            cache_home / "recombination_maps",
            "chr\tpos\trate\tcM\n1\t150\t1.0\t0.1\n",
        )
        return cache_home / "liftover"

    def test_a_chain_download_failure_is_a_download_error(self, chain_dir, serve_chain):
        serve_chain(DataDownloadError("simulated chain 404"))

        with pytest.raises(DataDownloadError, match="simulated chain 404"):
            get_recombination_rate_for_region(
                1, 1, 5000, species="canine", genome_build="canfam4"
            )

    def test_a_corrupt_cached_chain_is_downloaded_again(self, chain_dir, serve_chain):
        import gzip

        chain_dir.mkdir()
        (chain_dir / "canFam3ToCanFam4.over.chain.gz").write_bytes(b"not a chain")
        downloads = serve_chain(gzip.compress(self.CHAIN.encode()))

        frame = get_recombination_rate_for_region(
            1, 1, 5000, species="canine", genome_build="canfam4"
        )

        assert len(downloads) == 1
        assert frame["pos"].tolist() == [250]

    def test_a_chain_that_stays_unreadable_is_a_download_error(
        self, chain_dir, serve_chain
    ):
        serve_chain(b"<html>502</html>")

        with pytest.raises(DataDownloadError, match="unreadable"):
            get_recombination_rate_for_region(
                1, 1, 5000, species="canine", genome_build="canfam4"
            )


def test_a_lift_that_drops_the_whole_map_says_why(tmp_path, recwarn):
    """An empty overlay after liftover must say why, not return an empty frame."""
    (tmp_path / "chr1_recomb.tsv").write_text(
        "chr\tpos\trate\tcM\n1\t150\t42\t0.1\n1\t180\t40\t0.2\n"
    )

    with pytest.raises(ValidationError, match="chr1 is unknown to the liftover chain"):
        get_recombination_rate_for_region(
            1,
            100,
            200,
            species="canine",
            data_dir=str(tmp_path),
            lifter=InMemoryLifter({("chr2", 0): 0}),
        )

    assert list(recwarn) == []


def test_a_lifted_map_is_sorted_by_its_new_positions(tmp_path):
    """The overlay line is drawn left to right, whatever order the chain gives."""
    (tmp_path / "chr1_recomb.tsv").write_text(
        "chr\tpos\trate\tcM\n1\t1000\t0.5\t0.1\n1\t2000\t0.6\t0.2\n"
    )
    lifter = InMemoryLifter({("chr1", 999): 4_999, ("chr1", 1_999): 999})

    frame = get_recombination_rate_for_region(
        1, 1, 10_000, species="canine", data_dir=str(tmp_path), lifter=lifter
    )

    assert frame["pos"].tolist() == [1_000, 5_000]
    assert pd.isna(frame["rate"].iloc[0])
    assert frame["rate"].iloc[1] == 0.5


def test_forward_liftover_does_not_bridge_a_dropped_boundary(tmp_path):
    (tmp_path / "chr1_recomb.tsv").write_text(
        "pos\trate\n100\t2\n200\t7\n300\t9\n400\t0\n"
    )
    lifter = InMemoryLifter({("chr1", 99): 199, ("chr1", 299): 399, ("chr1", 399): 499})

    frame = get_recombination_rate_for_region(
        1, 250, 450, data_dir=tmp_path, lifter=lifter
    )

    assert frame["pos"].tolist() == [200, 400, 500]
    assert pd.isna(frame["rate"].iloc[0])
    assert frame["rate"].iloc[1] == 9


@pytest.mark.parametrize("managed", [False, True])
@pytest.mark.parametrize("lift", [False, True])
def test_map_file_keeps_the_boundary_of_a_missing_rate(
    cache_home, tmp_path, managed, lift
):
    content = "pos\trate\n100\t2\n200\tNA\n300\t0\n"
    if managed:
        write_canine_map_set(cache_home / "recombination_maps", content)
        data_dir = None
    else:
        (tmp_path / "chr1_recomb.tsv").write_text(content)
        data_dir = tmp_path

    lifter = (
        InMemoryLifter({("chr1", pos - 1): pos - 1 for pos in (100, 200, 300)})
        if lift
        else None
    )
    frame = get_recombination_rate_for_region(
        1, 125, 275, data_dir=data_dir, lifter=lifter
    )
    assert frame["pos"].tolist() == [100, 200, 300]
    assert frame["rate"].iloc[0] == 2
    assert pd.isna(frame["rate"].iloc[1])


@pytest.mark.parametrize(
    "content", ["", "pos\tcM\n100\t0.1\n", "pos\trate\n100\t1\n200\t2\textra\n"]
)
def test_unreadable_map_raises_a_typed_error(tmp_path, content):
    path = tmp_path / "chr1_recomb.tsv"
    path.write_text(content)

    with pytest.raises(DataDownloadError, match="chr1_recomb.tsv"):
        load_recombination_map(1, species=None, data_dir=tmp_path)


def test_reverse_liftover_keeps_rate_with_its_interval(tmp_path):
    from pylocuszoom.backends.composition import recombination_steps

    class ReverseLifter:
        def convert_coordinate(self, chrom, pos):
            return [(chrom, 398 - pos, "-", 1)]

    (tmp_path / "chr1_recomb.tsv").write_text("pos\trate\n100\t2\n200\t7\n300\t0\n")
    frame = get_recombination_rate_for_region(
        1, 125, 275, data_dir=str(tmp_path), lifter=ReverseLifter()
    )
    steps = recombination_steps(frame, 125, 275)
    assert steps["pos"].tolist() == [125, 200, 200, 275]
    assert steps["rate"].tolist() == [7, 7, 2, 2]


def test_lifted_rate_does_not_bridge_an_inversion_boundary(tmp_path):
    from pylocuszoom.backends.composition import recombination_steps

    class InversionLifter:
        def convert_coordinate(self, chrom, pos):
            if pos < 299:
                return [(chrom, pos, "+", 1)]
            return [(chrom, 698 - pos, "-", 1)]

    (tmp_path / "chr1_recomb.tsv").write_text(
        "pos\trate\n100\t1\n200\t3\n300\t7\n400\t9\n"
    )
    frame = get_recombination_rate_for_region(
        1, 100, 400, data_dir=str(tmp_path), lifter=InversionLifter()
    )
    steps = recombination_steps(frame, 100, 400)
    assert steps["rate"].iloc[:2].tolist() == [1, 1]
    assert steps["rate"].iloc[2:4].isna().all()
    assert steps["rate"].iloc[4:].tolist() == [7, 7]


class TestLiftMap:
    """Which intervals of a map stay known after a lift, and at what rate.

    MAP says the rate is 1 over 100-200, 3 over 200-300 and 7 over 300-400. Each
    expected dict gives, by target position, the rate of the interval starting
    there, or NAN if unknown. The last position keeps its row's source rate.
    """

    MAP = {100: 1.0, 200: 3.0, 300: 7.0, 400: 9.0}
    FORWARD = {
        100: (1100, "+"),
        200: (1200, "+"),
        300: (1300, "+"),
        400: (1400, "+"),
    }
    INVERTED = {
        100: (1400, "-"),
        200: (1300, "-"),
        300: (1200, "-"),
        400: (1100, "-"),
    }

    class TableLifter:
        """Serves ``{1-based source: (1-based target, strand)}`` on any chromosome."""

        def __init__(self, hits):
            self._hits = hits

        def convert_coordinate(self, chrom, pos):
            if pos + 1 not in self._hits:
                return []
            target, strand = self._hits[pos + 1]
            return [(chrom, target - 1, strand, 1)]

    @classmethod
    def lift(cls, rates, hits):
        df = pd.DataFrame({"pos": list(rates), "rate": list(rates.values())})
        return _lift_map(df, cls.TableLifter(hits), 1, None)

    @staticmethod
    def assert_rates(lifted, expected):
        assert lifted["pos"].tolist() == list(expected)
        assert lifted["rate"].tolist() == pytest.approx(
            list(expected.values()), nan_ok=True
        )

    def test_forward_neighbours_keep_their_rates(self):
        self.assert_rates(
            self.lift(self.MAP, self.FORWARD), {1100: 1, 1200: 3, 1300: 7, 1400: 9}
        )

    def test_an_inverted_interval_takes_the_rate_of_its_right_endpoint(self):
        # 1100-1200 is source 300-400, whose rate sits on 300, now at 1200.
        self.assert_rates(
            self.lift(self.MAP, self.INVERTED), {1100: 7, 1200: 3, 1300: 1, 1400: 1}
        )

    def test_an_inversion_between_forward_flanks_keeps_only_its_own_interval(self):
        hits = {
            100: (1100, "+"),
            200: (1300, "-"),
            300: (1200, "-"),
            400: (1400, "+"),
        }
        self.assert_rates(
            self.lift(self.MAP, hits), {1100: NAN, 1200: 3, 1300: NAN, 1400: 9}
        )

    @pytest.mark.parametrize(
        ("left", "right"),
        [((1100, "+"), (1200, "-")), ((1100, "-"), (1200, "+"))],
        ids=["forward-then-reverse", "reverse-then-forward"],
    )
    @pytest.mark.parametrize("source_order", [[100, 200], [200, 100]])
    def test_neighbours_on_different_strands_bound_no_known_interval(
        self, left, right, source_order
    ):
        lifted = self.lift(
            {100: 1.0, 200: 3.0}, dict(zip(source_order, (left, right), strict=True))
        )
        assert lifted["pos"].tolist() == [1100, 1200]
        assert pd.isna(lifted["rate"].iloc[0])

    @pytest.mark.parametrize(
        ("hits", "expected"),
        [
            ({100: (1200, "+"), 200: (1100, "+")}, {1100: NAN, 1200: 1}),
            ({100: (1100, "-"), 200: (1200, "-")}, {1100: NAN, 1200: 3}),
        ],
        ids=["forward-strand-swapped", "reverse-strand-not-swapped"],
    )
    def test_an_order_the_strand_contradicts_bounds_no_known_interval(
        self, hits, expected
    ):
        self.assert_rates(self.lift({100: 1.0, 200: 3.0}, hits), expected)

    @pytest.mark.parametrize(
        ("hits", "expected"),
        [
            (FORWARD, {1100: NAN, 1300: 7, 1400: 9}),
            (INVERTED, {1100: 7, 1200: NAN, 1400: 1}),
        ],
        ids=["forward", "inverted"],
    )
    def test_a_middle_row_that_does_not_lift_leaves_its_span_unknown(
        self, hits, expected
    ):
        hits = {source: hit for source, hit in hits.items() if source != 200}
        self.assert_rates(self.lift(self.MAP, hits), expected)

    @pytest.mark.parametrize(
        ("hits", "expected"),
        [
            ({100: (1100, "+"), 200: (1200, "+")}, {1100: 1, 1200: 3}),
            ({100: (1200, "-"), 200: (1100, "-")}, {1100: 1, 1200: 1}),
            ({300: (1300, "+")}, {1300: 7}),
            ({300: (1300, "-")}, {1300: 7}),
        ],
        ids=["forward", "inverted", "single-forward", "single-reverse"],
    )
    def test_the_last_row_keeps_the_rate_it_had(self, hits, expected):
        self.assert_rates(self.lift(self.MAP, hits), expected)

    @pytest.mark.parametrize(
        ("hits", "expected"),
        [
            (FORWARD, {1100: 1, 1200: 3, 1300: 7, 1400: 9}),
            (INVERTED, {1100: 7, 1200: 3, 1300: 1, 1400: 1}),
        ],
        ids=["forward", "inverted"],
    )
    def test_neither_row_order_nor_index_matters(self, hits, expected):
        """A loaded map keeps file order, with index gaps where pos was missing."""
        df = pd.DataFrame(
            {"pos": [300, 100, 400, 200], "rate": [7.0, 1.0, 9.0, 3.0]},
            index=[0, 2, 3, 7],
        )
        before = df.copy()

        self.assert_rates(_lift_map(df, self.TableLifter(hits), 1, None), expected)

        pd.testing.assert_frame_equal(df, before)

    @pytest.mark.parametrize(
        ("hits", "expected"),
        [
            (FORWARD, {1100: 1, 1200: NAN, 1300: 7, 1400: 9}),
            (INVERTED, {1100: 7, 1200: NAN, 1300: 1, 1400: 1}),
        ],
        ids=["forward", "inverted"],
    )
    def test_a_missing_source_rate_stays_with_its_interval(self, hits, expected):
        self.assert_rates(self.lift({**self.MAP, 200: NAN}, hits), expected)

    def test_a_map_with_no_lifted_position_is_an_error_that_counts_them(self):
        with pytest.raises(
            ValidationError,
            match="none of the 4 positions in the chr1 recombination map: 4 unmapped",
        ):
            self.lift(self.MAP, {})

    @pytest.mark.parametrize(
        ("chain_chrom", "reason"),
        [("chr1", "1 unmapped"), ("chr2", "chr1 is unknown to the liftover chain")],
    )
    def test_a_prefixed_chromosome_is_named_once_in_the_error(
        self, chain_chrom, reason
    ):
        df = pd.DataFrame({"pos": [100], "rate": [1.0]})
        lifter = InMemoryLifter({(chain_chrom, 0): 0})

        with pytest.raises(
            ValidationError, match=f"in the chr1 recombination map: {reason}"
        ):
            _lift_map(df, lifter, "chr1", None)

    def test_an_empty_map_lifts_to_an_empty_map(self, recwarn):
        assert self.lift({}, {}).empty
        assert list(recwarn) == []

    def test_the_build_names_the_chromosome_for_the_chain(self):
        df = pd.DataFrame({"pos": [100], "rate": [1.0]})
        lifter = InMemoryLifter({("chrX", 99): 1099})

        lifted = _lift_map(df, lifter, 39, GENOME_BUILDS["canfam3"])

        self.assert_rates(lifted, {1100: 1})
