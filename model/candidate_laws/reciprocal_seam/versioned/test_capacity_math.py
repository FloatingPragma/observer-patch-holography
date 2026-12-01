"""Compare the gateway capacity formula with explicit packet assignments."""

from itertools import combinations_with_replacement, product

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.versioned.capacity import (
    minimum_capacity,
    selected_capacity,
    sphere_capacity,
)
from model.candidate_laws.reciprocal_seam.versioned.schedule import execute_schedule


def assignment_oracle(masks):
    """Try every eligible slot for every packet and minimize the largest load."""
    choices = [[slot for slot in range(3) if mask & (1 << slot)] for mask in masks]
    return min(
        max(assignment.count(slot) for slot in range(3))
        for assignment in product(*choices)
    )


def test_all_eligibility_patterns_through_five_packets():
    for packet_count in range(6):
        for masks in combinations_with_replacement(range(1, 8), packet_count):
            counts = [masks.count(mask) for mask in range(8)]
            assert minimum_capacity(counts) == assignment_oracle(masks), masks


@pytest.mark.parametrize(
    ("counts", "expected"),
    [
        ([0, 0, 0, 0, 0, 0, 0, 0], 0),
        ([0, 0, 0, 0, 11, 0, 0, 0], 11),
        ([0, 0, 0, 5, 1, 0, 0, 0], 3),
        ([0, 2, 0, 2, 0, 0, 2, 0], 2),
        ([0, 0, 0, 0, 0, 0, 0, 8], 3),
    ],
)
def test_sparse_slots_ties_and_indivisible_packets(counts, expected):
    assert minimum_capacity(counts) == expected


@pytest.mark.parametrize(
    "counts",
    [
        [0] * 7,
        [0] * 9,
        [1, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, -1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0.5, 0, 0, 0],
    ],
)
def test_invalid_packet_counts(counts):
    with pytest.raises((TypeError, ValueError)):
        minimum_capacity(counts)


@pytest.fixture
def cube_and_isolate():
    # Each cube edge flips one address bit. Distance counts differing bits,
    # and each such bit gives a distinct eligible first ingress.
    peers = np.full((9, 3), -1, dtype=int)
    loads = np.arange(9) % 3
    receipts = np.full((9, 9), 65535, dtype=np.uint16)
    index = np.arange(9)
    receipts[index, index] = 4 * loads + 3
    for receiver in range(8):
        peers[receiver] = [receiver ^ (1 << slot) for slot in range(3)]
        for origin in range(8):
            bits = receiver ^ origin
            if bits:
                first_slot = (bits & -bits).bit_length() - 1
                receipts[receiver, origin] = 16 * bits.bit_count() + 4 * loads[origin] + first_slot
    return peers, loads, receipts


def test_full_journal_distinguishes_native_ties_from_balanced_routes(cube_and_isolate):
    observed = sphere_capacity(*cube_and_isolate)
    assert (observed["self"], observed["remote_readings"], observed["absent"]) == (9, 56, 16)
    assert observed["nonempty_receiver_versions"] == 24
    fixed = observed["recorded_ingress"]
    flexible = observed["any_predecessor"]
    assert (fixed["peak"], fixed["versions_over_one"]) == (2, 8)
    assert fixed["receivers_by_peak"] == {"0": 1, "2": 8}
    assert (flexible["peak"], flexible["versions_over_one"]) == (1, 0)
    assert flexible["receivers_by_peak"] == {"0": 1, "1": 8}


@pytest.mark.parametrize("change", ["change_tie", "delay", "remove", "change_load"])
def test_journal_rejects_modified_first_record(cube_and_isolate, change):
    peers, loads, receipts = cube_and_isolate
    # Origin 3 is two edges from receiver 0 and can enter at slot 0 or 1.
    receipt = int(receipts[0, 3])
    replacements = {
        "change_tie": receipt + 1,
        "delay": receipt + 16,
        "remove": 65535,
        "change_load": receipt ^ 4,
    }
    receipts[0, 3] = replacements[change]
    with pytest.raises(ValueError):
        sphere_capacity(peers, loads, receipts)


def test_selected_last_version_with_only_slot_zero():
    observed = selected_capacity(
        "synthetic",
        np.array([4, 9, 12, 14]),
        np.array([0, 1, 2, 2]),
        np.array([3, 0, 0, 0]),
    )
    assert observed["recorded_ingress_peak"] == 2
    assert observed["versions_over_one"] == 1
    assert observed["witness"] == {"version": 2, "ingress": 0, "first_origin_offsets": [12, 14]}


def test_offline_schedule_preserves_recorded_or_only_eligible_ingresses(cube_and_isolate):
    assert execute_schedule(*cube_and_isolate, 2, preserve_ingress=True) == 0
    with pytest.raises(ValueError, match="capacity"):
        execute_schedule(*cube_and_isolate, 1, preserve_ingress=True)
    # Each cube receiver must change at least one of its two conflicting ties.
    assert execute_schedule(*cube_and_isolate, 1, preserve_ingress=False) >= 8


def test_owner_iteration_cannot_relay_same_version(cube_and_isolate):
    peers, loads, receipts = cube_and_isolate
    # Owners 1 and 2 have acquired origin 0 when receiver 3 is processed
    # in the first version. Their new records first become sendable at 2.
    receipts[3, 0] -= 16
    with pytest.raises(ValueError, match="capacity"):
        execute_schedule(peers, loads, receipts, 8, preserve_ingress=False)


def test_schedule_cannot_copy_timetable_load(cube_and_isolate):
    peers, loads, receipts = cube_and_isolate
    receipts[0, 3] ^= 4
    with pytest.raises(ValueError, match="reproduce"):
        execute_schedule(peers, loads, receipts, 2, preserve_ingress=True)
