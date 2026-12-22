"""Liftover correctness against pyliftover's real coordinate contract.

pyliftover takes and returns 0-based positions, while every position column in
this package is 1-based. ``SPLIT_CHAIN`` puts a block boundary exactly where an
off-by-one query lands in the wrong block, so these tests use real pyliftover
rather than a fake that could encode the wrong contract.
"""

import pandas as pd
import pytest
from pyliftover import LiftOver

from pylocuszoom import CoordinateLifter, LiftoverConfig, liftover_region
from pylocuszoom._liftover import InMemoryLifter
from pylocuszoom.exceptions import ValidationError
from pylocuszoom.recombination import get_recombination_rate_for_region
from tests.conftest import SPLIT_CHAIN


@pytest.fixture
def split_lifter(tmp_path):
    path = tmp_path / "split.chain"
    path.write_text(SPLIT_CHAIN)
    return LiftOver(str(path))


class TestLiftoverRegion:
    """The public region liftover behind regional plots across builds."""

    @pytest.mark.parametrize(
        "value",
        [100.75, "100.000000000000001", float("inf"), pd.NA, True, 0, 2**63, 10**310],
    )
    @pytest.mark.parametrize("role", ["bp", "lead_pos"])
    def test_coordinates_are_validated_before_lifting(self, role, value):
        frame = pd.DataFrame(
            {"bp": pd.Series([value if role == "bp" else 100], dtype=object)}
        )
        lifter = InMemoryLifter({("chr1", 99): 199})
        with pytest.raises(ValidationError, match=role):
            liftover_region(
                frame,
                chrom=1,
                lifter=lifter,
                pos_col="bp",
                lead_pos=value if role == "lead_pos" else 100,
            )

    @pytest.mark.parametrize("columns", [["other"], ["bp", "bp"]])
    def test_position_needs_one_unambiguous_column(self, columns):
        frame = pd.DataFrame([[100] * len(columns)], columns=columns)
        with pytest.raises(ValidationError, match="bp"):
            liftover_region(frame, chrom=1, lifter=InMemoryLifter({}), pos_col="bp")

    def test_numeric_strings_are_ordered_as_positions(self):
        frame = pd.DataFrame({"pos": ["100", "20"]})
        lifter = InMemoryLifter({("chr1", 99): 199, ("chr1", 19): 119})
        result = liftover_region(frame, chrom=1, lifter=lifter)
        assert result.lifted_df["pos"].tolist() == [200, 120]
        assert result.is_collinear

    @pytest.mark.parametrize("target", [100.75, float("inf"), -1, 2**63 - 1])
    def test_lifter_cannot_supply_an_invalid_target(self, target):
        lifter = InMemoryLifter({("chr1", 99): target})
        with pytest.raises(ValidationError, match="target"):
            liftover_region(pd.DataFrame({"pos": [100]}), chrom=1, lifter=lifter)

    @pytest.fixture
    def region_df(self):
        return pd.DataFrame(
            {
                "pos": [100, 200, 300],
                "p_value": [1e-9, 1e-3, 0.2],
                "rs": ["rsA", "rsB", "rsC"],
                "R2": [1.0, 0.5, 0.1],
            }
        )

    def test_real_chain_lifts_block_edge_and_drops_other_chromosome(self, split_lifter):
        df = pd.DataFrame({"pos": [1000, 1500], "p_value": [1e-8, 1e-3]})

        result = liftover_region(df, chrom=1, lifter=split_lifter, lead_pos=1000)

        assert result.lifted_df["pos"].tolist() == [1100]
        assert result.lead_pos == 1100
        assert (result.n_lifted, result.n_cross_chrom, result.n_dropped) == (1, 1, 1)

    def test_pyliftover_satisfies_the_protocol(self, split_lifter):
        assert isinstance(split_lifter, CoordinateLifter)

    def test_keeps_other_columns_and_row_order(self, region_df):
        lifter = InMemoryLifter(
            {("chr1", 99): 1099, ("chr1", 199): 1199, ("chr1", 299): 1299}
        )

        result = liftover_region(region_df, chrom=1, lifter=lifter, lead_pos=100)

        assert result.lifted_df["pos"].tolist() == [1100, 1200, 1300]
        assert result.lifted_df["R2"].tolist() == [1.0, 0.5, 0.1]
        assert (result.start, result.end, result.lead_pos) == (1100, 1300, 1100)
        assert result.is_collinear is True
        assert result.source_lead_pos == 100

    def test_counts_every_drop_reason(self, region_df):
        df = pd.concat([region_df, region_df.iloc[[0]].assign(pos=400)])
        lifter = InMemoryLifter(
            {
                ("chr1", 99): 1099,
                ("chr1", 199): [1199, 4999],
                ("chr1", 299): ("chr5", 1299),
            }
        )

        result = liftover_region(df, chrom="chr1", lifter=lifter)

        assert result.lifted_df["rs"].tolist() == ["rsA"]
        assert (result.n_unmapped, result.n_multimapped, result.n_cross_chrom) == (
            1,
            1,
            1,
        )
        assert (result.n_dropped, result.n_input) == (3, 4)

    def test_detects_local_rearrangement(self, region_df):
        lifter = InMemoryLifter(
            {("chr1", 99): 2999, ("chr1", 199): 1999, ("chr1", 299): 999}
        )

        result = liftover_region(region_df, chrom=1, lifter=lifter)

        assert result.is_collinear is False

    def test_nothing_lifts(self, region_df):
        result = liftover_region(
            region_df, chrom=1, lifter=InMemoryLifter({("chr1", 5): 5})
        )

        assert result.lifted_df.empty
        assert (result.start, result.end) == (None, None)
        assert result.n_unmapped == 3

    def test_reports_a_chromosome_the_chain_lacks_without_warning(
        self, region_df, recwarn
    ):
        result = liftover_region(
            region_df, chrom=1, lifter=InMemoryLifter({("chr2", 0): 0})
        )

        assert result.chain_has_chrom is False
        assert result.lifted_df.empty
        assert list(recwarn) == []

    @pytest.mark.parametrize("chrom", [39, "39", 41, "XY", "X", "chrX"])
    def test_canine_plink_x_codes_query_chr_x(self, chrom, tmp_path):
        path = tmp_path / "x.chain"
        path.write_text(
            "chain 1000 chrX 5000 + 0 1000 chrX 5000 + 100 1100 1\n1000\n\n"
        )
        df = pd.DataFrame({"pos": [1000], "p_value": [1e-9]})

        result = liftover_region(
            df,
            chrom=chrom,
            lifter=LiftOver(str(path)),
            build="canfam3",
        )

        assert result.lifted_df["pos"].tolist() == [1100]

    @pytest.mark.parametrize("chrom", [19, 21, "XY"])
    def test_feline_plink_x_codes_query_chr_x(self, chrom):
        lifter = InMemoryLifter({("chrX", 99): 1099})
        df = pd.DataFrame({"pos": [100], "p_value": [1e-9]})

        result = liftover_region(df, chrom=chrom, lifter=lifter, build="felCat9")

        assert result.lifted_df["pos"].tolist() == [1100]

    def test_numeric_x_code_is_not_aliased_without_a_build(self):
        lifter = InMemoryLifter({("chrX", 99): 1099, ("chr39", 0): 0})
        df = pd.DataFrame({"pos": [100], "p_value": [1e-9]})

        result = liftover_region(df, chrom=39, lifter=lifter)

        assert result.lifted_df.empty


class TestLiftoverConfig:
    def test_rejects_lifter_and_chain_together(self):
        with pytest.raises(ValueError, match="either lifter or chain_path"):
            LiftoverConfig(lifter=InMemoryLifter({}), chain_path="x.chain")

    def test_lift_recombination_needs_a_chain(self):
        with pytest.raises(ValueError, match="lift_recombination requires"):
            LiftoverConfig(lift_recombination=True)

    def test_rejects_an_object_that_is_not_a_lifter(self):
        with pytest.raises(ValueError):
            LiftoverConfig(lifter=object())

    def test_chain_path_loads_pyliftover(self, tmp_path):
        path = tmp_path / "split.chain"
        path.write_text(SPLIT_CHAIN)

        lifter = LiftoverConfig(chain_path=path).resolve()

        assert lifter.convert_coordinate("chr1", 999)[0][:2] == ("chr1", 1099)

    def test_chain_path_accepts_an_unhashable_path_like(self, tmp_path):
        path = tmp_path / "split.chain"
        path.write_text(SPLIT_CHAIN)

        class UnhashablePath:
            __hash__ = None

            def __fspath__(self):
                return str(path)

        lifter = LiftoverConfig(chain_path=UnhashablePath()).resolve()

        assert lifter.convert_coordinate("chr1", 999)[0][:2] == ("chr1", 1099)

    def test_default_is_no_liftover(self):
        assert LiftoverConfig().resolve() is None


class TestRecombinationLifter:
    def test_caller_lifter_replaces_the_registered_chain(self, tmp_path):
        (tmp_path / "chr1_recomb.tsv").write_text(
            "chr\tpos\trate\tcM\n1\t1000\t0.5\t0.1\n1\t2000\t0.7\t0.2\n"
        )
        lifter = InMemoryLifter({("chr1", 999): 10_999, ("chr1", 1_999): 11_999})

        result = get_recombination_rate_for_region(
            chrom=1,
            start=10_000,
            end=12_500,
            species="canine",
            data_dir=str(tmp_path),
            genome_build="canfam4",
            lifter=lifter,
        )

        assert result["pos"].tolist() == [11_000, 12_000]


@pytest.mark.parametrize("content", [None, "chain bad header\n", "not a chain\n"])
def test_unreadable_caller_chain_is_a_validation_error(tmp_path, content):
    path = tmp_path / "invalid.chain"
    if content is not None:
        path.write_text(content)

    with pytest.raises(ValidationError, match="invalid.chain"):
        LiftoverConfig(chain_path=path).resolve()
