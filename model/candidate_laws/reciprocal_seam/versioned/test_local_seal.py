"""Local closure from disclosed slots, including withheld and delayed reports."""

import pytest

from model.candidate_laws.reciprocal_seam.versioned.local_seal import (
    LocalSealReader,
    local_seal_run,
)


# The center's first slot points away from the least-addressed leaf.
PATH_AND_ISOLATE = [[-1, 1, -1], [2, -1, 0], [-1, -1, 1], [-1, -1, -1]]
LOADS = [2, 0, 1, 2]


def issued_reports(peers, loads, owners):
    return {
        4 * owner + index: value
        for owner in owners
        for index, value in enumerate([loads[owner], *peers[owner]])
    }


def test_path_leaves_need_packets_sent_after_center_seals():
    run = local_seal_run(PATH_AND_ISOLATE, LOADS)
    component = issued_reports(PATH_AND_ISOLATE, LOADS, [0, 1, 2])
    assert run.books == [component, component, component, {12: 2, 13: -1, 14: -1, 15: -1}]
    # At cuts 1 through 4 the center receives one report from each leaf.
    # It then sends the two leaves' reports in pairs, first 0 and then 2.
    assert run.seal_versions == [12, 4, 11, 0]
    assert run.last_arrival_versions == run.seal_versions
    assert run.post_seal_entries == [0, 0, 0, 0]
    assert run.broadcasts == [12, 12, 12, 0]
    assert run.directed_packets == 48
    assert run.directed_by_kind == [12, 12, 12, 12]
    assert (run.last_send_cut, run.quiet_cut) == (13, 14)


@pytest.mark.parametrize("withheld_slot", [0, 1])
def test_unissued_open_or_closed_slot_blocks_its_component(withheld_slot):
    # Two components with an edge and one singleton. Owner 0's slot 0
    # is open and slot 1 closed. Either withheld atom is an obligation.
    peers = [[1, -1, -1], [-1, 0, -1], [-1, -1, 3], [2, -1, -1], [-1, -1, -1]]
    loads = [1, 2, 0, 0, 1]
    run = local_seal_run(peers, loads, withheld=(0, withheld_slot))
    partial = issued_reports(peers, loads, [0, 1])
    del partial[1 + withheld_slot]
    other = issued_reports(peers, loads, [2, 3])
    assert run.books == [partial, partial, other, other, issued_reports(peers, loads, [4])]
    assert run.seal_versions == [-1, -1, 4, 4, 0]
    assert run.broadcasts == [7, 7, 8, 8, 0]
    assert run.directed_packets == 30
    counts = [8, 8, 8, 8]
    counts[1 + withheld_slot] -= 2
    assert run.directed_by_kind == counts


def test_withheld_closed_mark_on_singleton_cannot_be_inferred_from_silence():
    peers = [[-1, -1, -1]]
    complete = local_seal_run(peers, [0])
    withheld = local_seal_run(peers, [0], withheld=(0, 2))
    assert complete.seal_versions == [0]
    assert withheld.seal_versions == [-1]
    assert withheld.books == [{0: 0, 1: -1, 2: -1}]
    for run in (complete, withheld):
        assert run.broadcasts == [0]
        assert run.directed_packets == 0
        assert (run.last_send_cut, run.quiet_cut) == (0, 1)


def test_empty_cut_cannot_resolve_an_undisclosed_gateway():
    # Both address books have owner 1 as the only neighbor of owner 0.
    # Its outstanding slot may name a third owner or carry a closed mark.
    short = LocalSealReader(0)
    long = LocalSealReader(0)
    for reader in (short, long):
        reader.observe([(0, 2), (1, 1), (2, -1), (3, -1)], 0)
        reader.observe([(4, 1), (5, 0), (7, -1)], 1)
        reader.observe([], 2)
        assert reader.missing == {6}
        assert reader.seal_version == -1
    short.observe([(6, -1)], 3)
    assert short.seal_version == 3
    long.observe([(6, 2)], 3)
    assert long.seal_version == -1
    assert long.missing == {8, 9, 10, 11}
    long.observe([(8, 0), (9, -1), (10, 1), (11, -1)], 4)
    assert long.seal_version == 4
    long.observe([(10, 1)], 5)
    assert long.seal_version == long.last_arrival_version == 4


def test_postseal_audit_distinguishes_duplicates_from_fresh_attributed_entries():
    reader = LocalSealReader(0)
    reader.observe([(0, 2), (1, -1), (2, -1), (3, -1)], 0)
    assert reader.seal_version == 0
    reader.observe([(0, 2)], 1)
    assert reader.post_seal_entries == 0
    # Inject a report that a faithful isolated port could never supply.
    # The audit would detect an invalid early seal on this trace.
    reader.observe([(4, 0)], 2)
    assert reader.seal_version == 0
    assert reader.post_seal_entries == 1
    assert reader.last_arrival_version == 2
    assert reader.missing == {5, 6, 7}
