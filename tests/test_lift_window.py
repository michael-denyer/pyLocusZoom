"""The window a regional liftover draws, and the leads it keeps."""

import pandas as pd
import pytest
from hypothesis import assume, given
from hypothesis import strategies as st

from pylocuszoom._liftover import InMemoryLifter, LeadDrop, lift_window
from pylocuszoom.exceptions import ValidationError


@st.composite
def _lift_cases(draw, identity=False):
    """A region, one to three frames around it, and a lifter for their SNPs."""
    start = draw(st.integers(min_value=1, max_value=1_000_000))
    end = start + draw(st.integers(min_value=1, max_value=1_000_000))
    frames, leads, mapping = [], [], {("chr1", -1): 0}
    for _ in range(draw(st.integers(min_value=1, max_value=3))):
        positions = draw(
            st.lists(
                st.integers(min_value=max(1, start - 1_000), max_value=end + 1_000),
                min_size=1,
                max_size=20,
            )
        )
        for pos in positions:
            target = (
                pos
                if identity
                else draw(st.none() | st.integers(min_value=1, max_value=5_000_000))
            )
            if target is not None:
                mapping[("chr1", pos - 1)] = target - 1
        frames.append(pd.DataFrame({"chr": 1, "pos": positions, "p_value": 0.5}))
        # A lead is any position of the region, a row of its frame or not.
        lead = draw(st.none() | st.integers(min_value=start, max_value=end))
        if lead is not None and not identity and ("chr1", lead - 1) not in mapping:
            # Off a row it lifts anywhere, or onto a position a SNP lifted to.
            target = draw(
                st.none()
                | st.integers(min_value=1, max_value=5_000_000)
                | st.sampled_from(sorted(mapping.values())).map(lambda hit: hit + 1)
            )
            if target is not None:
                mapping[("chr1", lead - 1)] = target - 1
        leads.append(lead)
    return start, end, frames, leads, InMemoryLifter(mapping)


def _lift(start, end, frames, leads, lifter):
    return lift_window(
        (
            (frame.loc[frame["pos"].between(start, end)], lead)
            for frame, lead in zip(frames, leads, strict=True)
        ),
        chrom=1,
        start=start,
        end=end,
        lifter=lifter,
        build=None,
    )


class TestLiftWindowProperties:
    """Invariants of the window every regional liftover goes through."""

    @given(_lift_cases())
    def test_window_holds_every_lifted_snp_and_lead(self, case):
        try:
            window = _lift(*case)
        except ValidationError:
            return  # A frame with no lifted SNP in the region; pinned elsewhere.

        _, _, frames, leads, _ = case
        assert 1 <= window.start < window.end
        for source, source_lead, panel in zip(
            frames, leads, window.panels, strict=True
        ):
            lifted = panel.result.lifted_df
            assert window.start <= lifted["pos"].min()
            assert lifted["pos"].max() <= window.end
            assert panel.result.source_lead_pos == source_lead
            if source_lead is None or panel.drop is not None:
                assert panel.source_lead_rows is None
                continue
            lead = panel.result.lead_pos
            assert window.start <= lead <= window.end
            positions = source.loc[lifted.index, "pos"]
            assert panel.source_lead_rows.equals(
                positions.index[positions.eq(source_lead)]
            )
            # Only a lead that is a lifted row may share a lifted row's position.
            if panel.source_lead_rows.empty:
                assert lead not in lifted["pos"].tolist()

    @given(_lift_cases(identity=True))
    def test_an_identity_lift_keeps_the_requested_window(self, case):
        start, end, frames, _, _ = case
        assume(all(frame["pos"].between(start, end).any() for frame in frames))

        window = _lift(*case)

        assert (window.start, window.end) == (start, end)
        for before, panel in zip(frames, window.panels, strict=True):
            in_region = before[before["pos"].between(start, end)]
            assert panel.result.lifted_df["pos"].tolist() == in_region["pos"].tolist()


class TestLiftWindowLeads:
    """A lead lifts on its own, so it is checked against the lifted rows."""

    @pytest.fixture
    def frame(self):
        return pd.DataFrame({"chr": 1, "pos": [100, 200], "p_value": [1e-9, 1e-3]})

    def test_a_lead_lifting_outside_the_window_is_dropped_with_a_note(self, frame):
        lifter = InMemoryLifter(
            {("chr1", 99): 99, ("chr1", 149): 4_999, ("chr1", 199): 199}
        )

        window = _lift(50, 250, [frame], [150], lifter)

        assert (window.start, window.end) == (50, 250)
        assert window.panels[0].source_lead_rows is None
        assert window.panels[0].drop is LeadDrop.OUTSIDE_WINDOW
        assert window.notes == ()

    def test_a_lead_that_is_no_row_lifting_onto_a_snp_is_dropped_with_a_note(
        self, frame
    ):
        lifter = InMemoryLifter(
            {("chr1", 99): 99, ("chr1", 149): 299, ("chr1", 199): 299}
        )

        window = _lift(50, 250, [frame], [150], lifter)

        assert window.panels[0].result.lifted_df["pos"].tolist() == [100, 300]
        assert window.panels[0].source_lead_rows is None
        assert window.panels[0].drop is LeadDrop.ON_ANOTHER_SNP
        assert window.notes == ()

    def test_a_lead_that_does_not_lift_is_dropped_with_its_reason(self, frame):
        lifter = InMemoryLifter({("chr1", 99): 99, ("chr1", 199): 199})

        window = _lift(50, 250, [frame], [150], lifter)

        assert window.panels[0].source_lead_rows is None
        assert window.panels[0].drop is LeadDrop.UNLIFTED

    def test_each_reason_reads_as_a_sentence_about_the_lead(self):
        assert [drop.describe(1, 150, None) for drop in LeadDrop] == [
            "Lead SNP at chr1:150 did not lift to the target build",
            "Lead SNP at chr1:150 is not a SNP of the data and lifted onto "
            "another SNP's position in the target build",
            "Lead SNP at chr1:150 lifted outside the window of the region's "
            "SNPs in the target build",
        ]

    def test_a_lead_that_is_a_row_keeps_its_lifted_position(self, frame):
        lifter = InMemoryLifter({("chr1", 99): 99, ("chr1", 199): 299})

        window = _lift(50, 250, [frame], [200], lifter)

        assert window.panels[0].result.lead_pos == 300
        assert window.panels[0].source_lead_rows.tolist() == [1]
        assert window.panels[0].drop is None
        assert window.notes == ()
