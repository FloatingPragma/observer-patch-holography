"""Packet comparison on named gateways, including disconnected observers."""

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.versioned.packet_law import packet_comparison, packet_journal


def test_fifo_delay_and_quiet_comparison_before_a_later_arrival():
    peers = [[1, -1, -1], [0, 2, -1], [1, 3, -1], [2, -1, -1], [-1, -1, -1]]
    loads = [1, 1, 0, 2, 1]
    run = packet_journal(peers, loads)
    assert run.broadcasts[1] == [1, 0, 2, 3, -1, -1]
    assert run.version[0].tolist() == [0, 1, 3, 4, -1]
    assert run.ingress[0].tolist() == [3, 0, 0, 0, -1]
    assert run.quiet_cut.tolist() == [6, 6, 6, 6, 1]
    assert run.broadcasts[4] == [-1]
    for receiver in range(4):
        assert run.load[receiver].tolist() == loads[:4] + [-1]
        assert sorted(o for o in run.broadcasts[receiver] if o >= 0) == list(range(4))
    assert run.load[4].tolist() == [-1, -1, -1, -1, 1]

    archive = np.array([
        [7, 20, 32, 56, 65535], [20, 7, 17, 41, 65535],
        [36, 20, 3, 25, 65535], [52, 36, 16, 11, 65535],
        [65535, 65535, 65535, 65535, 7],
    ], dtype=np.uint16)
    diagnostic = packet_comparison(peers, loads, archive)["passive_reader_stopping_at_first_empty"]
    assert diagnostic == {
        "receivers_missing_later_arrivals": 3,
        "missed_remote_readings": 4,
        "first_receiver_witness": {
            "receiver": 0, "first_quiet_version": 2, "next_arrival_version": 3,
            "origin": 2, "ingress": 0, "load": 0, "missed_remote_readings": 2,
        },
    }


def test_lowest_native_ingress_wins_simultaneous_offers():
    peers = [[2, -1, 1], [0, 3, -1], [3, -1, 0], [1, 2, -1]]
    run = packet_journal(peers, [0, 1, 1, 2])
    assert run.broadcasts[1][:3] == [1, 0, 3]
    assert run.broadcasts[2][:3] == [2, 0, 3]
    assert (run.version[0, 3], run.ingress[0, 3], run.load[0, 3]) == (3, 0, 2)


def test_census_covers_absences_self_records_and_failed_comparisons():
    peers = [[1, -1, -1], [0, -1, -1], [-1, -1, -1]]
    loads = [1, 2, 0]
    archive = np.array([[7, 24, 65535], [20, 11, 65535], [65535, 65535, 3]], dtype=np.uint16)
    result = packet_comparison(peers, loads, archive)
    assert result["ordered_pairs"] == 9
    assert result["self_records"] == 3
    assert result["absent_in_both"] == 4
    assert result["present_in_both"] == result["same_version"] == 5
    assert result["first_difference_by_receiver_origin"] is None
    assert result["changed_first_receipts"] == result["changed_loads"] == 0
    assert result["packet_comparisons_through_component_quiet_cut"] == 7
    assert result["packet_productive_comparisons"] == 2
    assert result["packet_no_arrival_comparisons"] == 5

    broken = archive.copy()
    broken[0, 1] = 65535
    broken[2, 0] = 20
    broken[1, 0] = 32 | 8 | 1
    result = packet_comparison(peers, loads, broken)
    assert result["spurious_in_packet"] == result["missing_from_packet"] == 1
    assert result["earlier"] == result["changed_ingress"] == result["changed_loads"] == 1
    assert result["changed_first_receipts"] == 3
    assert result["first_difference_by_receiver_origin"] == {
        "receiver": 0, "origin": 1, "archive": None, "packet": {"version": 1, "ingress": 0, "load": 2}
    }


@pytest.mark.parametrize(
    "peers, loads",
    [([[1, -1, -1], [-1, -1, -1]], [1, 0]), ([[0, -1, -1]], [1]),
     ([[1, 1, -1], [0, -1, -1]], [1, 0]), ([[-1, -1, -1]], [3])],
)
def test_invalid_preparations(peers, loads):
    with pytest.raises(ValueError):
        packet_journal(peers, loads)
