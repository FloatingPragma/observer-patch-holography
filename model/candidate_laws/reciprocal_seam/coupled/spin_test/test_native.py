import itertools
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.coupled.native import HERE
from model.candidate_laws.reciprocal_seam.coupled.gauge.pointed_chart import choose_frame
from model.candidate_laws.reciprocal_seam.coupled.spin_test import native


@pytest.fixture
def records():
    # A complete four-owner chart with one mutually accepted double/vacancy
    # edge. The acquisition has the original partner as its own receiver.
    peers = np.array([[j for j in range(4) if j != i] for i in range(4)])
    back = np.array([[list(peers[j]).index(i) for j in peers[i]] for i in range(4)])
    rows = np.full((4, 48), 255, np.uint8)
    rows[:, 0] = [2, 1, 1, 0]
    rows[:, 1] = 1
    rows[:, 2] = [2, 1, 1, 2]
    rows[[0, 3], 3] = [2, 0]
    rows[:, 7] = [4, 0, 0, 1]
    for i, ballot in enumerate([0, 3, 2, 1]):
        rows[i, 14:22] = list(ballot.to_bytes(8, "little"))
        for s, j in enumerate(peers[i]):
            rows[i, 4+s] = rows[i, 0] + 4*rows[j, 0] + (16 if {i, j} == {0, 3} else 48)
    rows[:, 47] = 1
    rows[0, 22:25] = [1, 2, 0]
    rows[0, 29] = 0
    rows[0, 34:37] = [9, 1, 2]  # Y and Z, raw 10, corrected 01 (active bit first).
    rows[3, 22] = 3
    rows[3, 37] = 18
    rows[3, 45:47] = [2, 2]
    return rows, peers, back


def test_formation_is_enrolled_on_cut_one_even_when_terminals_are_destroyed(records):
    rows, peers, back = records
    rows[:, 22:] = 255
    assert native.formations(rows[:, :22], peers, back) == ((0, 3),)
    # The claimed outcome and both endpoints' payload can be forged together;
    # the guard is still fixed by the prepared loads and mutual offers.
    rows[[0, 3], [6, 4]] -= 16
    rows[[0, 3], 2:4] = [0, 255]
    with pytest.raises(ValueError, match="guard"):
        native.formations(rows[:, :22], peers, back)


@pytest.mark.parametrize("damage", ["held bit", "held axis", "receiver", "failed booking", "phantom"])
def test_observer_comparisons(records, damage):
    rows, peers, back = records
    pairs = native.formations(rows[:, :22], peers, back)
    report = native.compare_records(rows, pairs, peers, back)
    assert report["events"][0]["axes"] == [1, 2]
    assert report["events"][0]["owners"] == [0, 3, 3]
    if damage == "failed booking":
        rows[0, 22] = 7
    elif damage == "phantom":
        rows[1, 46] = 0
    else:
        rows[3, {"held bit": 46, "held axis": 45, "receiver": 37}[damage]] ^= 1
    with pytest.raises(ValueError):
        native.compare_records(rows, pairs, peers, back)
    if damage == "failed booking":
        rows[0, 34:37] = rows[3, 45:47] = 255
        rows[3, 37] = 255
        retained = native.compare_records(rows, pairs, peers, back)
        assert retained == {"formed": 1, "acquisition": {"lost_exclusive_sibling_reservation": 1}, "events": []}


@pytest.mark.parametrize("column", [34, 35, 36, 37, 38, 39])
def test_unattributed_spin_at_active_or_receiving_owner_is_rejected(records, column):
    rows, peers, back = records
    rows[2, column] = 1 if column < 37 else 18
    with pytest.raises(ValueError, match="unattributed"):
        native.compare_records(rows, ((0, 3),), peers, back)


def test_redirected_receiver_copy_is_rejected_even_when_its_bits_agree(records):
    rows, peers, back = records
    rows[0, 23] = 1
    rows[2, 37] = rows[3, 37]
    rows[3, 37] = 255
    with pytest.raises(ValueError, match="booked native sibling"):
        native.compare_records(rows, ((0, 3),), peers, back)


def test_a_changed_source_preserves_every_active_draw(records):
    rows, peers, back = records
    report = native.compare_records(rows, ((0, 3),), peers, back)
    changed = rows.copy()
    changed[0, 35] ^= 2
    changed[3, 46] ^= 1
    native.check_same_apparatus(rows, changed, report)
    changed[0, 35] ^= 1
    with pytest.raises(ValueError, match="common apparatus"):
        native.check_same_apparatus(rows, changed, report)


def test_intervention_requires_changed_active_record_and_an_unchanged_held_setting(records):
    rows, peers, back = records
    report = native.compare_records(rows, ((0, 3),), peers, back)
    with pytest.raises(ValueError, match="Logged weak axes"):
        native.check_same_apparatus(rows, rows.copy(), report, active_offset=1)
    changed = rows.copy()
    changed[0, 34] = 2 + 4*2  # Y->Z; the held setting was and remains Z.
    native.check_same_apparatus(rows, changed, report, active_offset=1)
    changed[0, 34] -= 4
    with pytest.raises(ValueError, match="Logged weak axes"):
        native.check_same_apparatus(rows, changed, report, active_offset=1)


def test_only_the_held_transverse_columns_lose_correlation():
    layout_and_probabilities = b"RSCPv2\0\0" + bytes(native.NUMERIC_OFFSET + 8*native.PROBABILITIES - 8)
    spin = np.full(native.SPIN_SHAPE, 0.25, "<f8")
    original = layout_and_probabilities + spin.tobytes()
    for mode in ("independent", "z_dephased"):
        changed = native.changed_table(original, mode)
        assert changed.startswith(layout_and_probabilities)
        tensor = np.frombuffer(changed, "<f8", offset=len(layout_and_probabilities)).reshape(native.SPIN_SHAPE)
        assert np.all(tensor[:, :, :, :2] == 0)
        assert np.all(tensor[:, :, :, 2] == (0.25 if mode == "z_dephased" else 0))
    with pytest.raises(ValueError, match="layout"):
        native.changed_table(original[:-1], "independent")


def test_archive_must_authenticate_before_any_extraction():
    with pytest.raises(ValueError, match="source archive"):
        native.deposited_table(HERE / "pilot-audit.json", b"")


def test_frame_ambiguity_fails_under_optimization():
    program = ("from model.candidate_laws.reciprocal_seam.coupled.gauge.pointed_chart "
               "import AmbiguousFrame, choose_frame\n"
               "try: choose_frame([(0,1,2),(0,2,1)], (0,1,2), 0)\n"
               "except AmbiguousFrame: pass\n"
               "else: raise RuntimeError('Ambiguous frame admitted')")
    subprocess.run([sys.executable, "-OB", "-c", program], check=True)
    source = json.loads((HERE / "gauge" / "atomic-rechart.json").read_text())
    group = [tuple(row["map"]) for row in source["port_maps_and_native_word_witnesses"]]
    for mouths in itertools.combinations(range(12), 3):
        for pointer in mouths:
            assert choose_frame(group, mouths, pointer)[pointer] == 0


@pytest.mark.skipif(os.name != "posix", reason="The native simulator uses POSIX mmap")
def test_native_simulator_reproduces_formation_and_two_changed_sources():
    report = native.replay()
    original = report["original"]
    assert original["formed"] == sum(original["acquisition"].values()) == 20
    assert original["acquisition"] == {"acquired": 6, "endpoint_declined": 1,
                                       "lost_exclusive_sibling_reservation": 13}
    assert sum(held != receiver for _, held, receiver in (e["owners"] for e in original["events"])) == 3
    for mode, counts in [("independent", [2, 2]), ("z_dephased", [1, 1])]:
        paired = list(zip(original["events"], report[mode]["events"], strict=True))
        assert [sum(a[arm] != b[arm] for a, b in paired) for arm in ("raw", "corrected")] == counts
        if mode == "z_dephased":
            assert all(a == b for a, b in paired if a["axes"][1] == 2)


@pytest.mark.skipif(os.name != "posix", reason="The native simulator uses POSIX mmap")
def test_actual_shifted_choices_and_uninformed_held_predictor():
    report = native.replay(intervene=True)
    original = report["original"]
    panels = report["fixed_seed_active_intervention"]
    assert panels["raw"] == {"baseline_predictor_misses": [3, 4],
                             "best_fixed_held_bit_misses_over_three_offsets": 5, "three_offset_readings": 18}
    assert panels["corrected"] == {"baseline_predictor_misses": [1, 1],
                                   "best_fixed_held_bit_misses_over_three_offsets": 2, "three_offset_readings": 18}
    for offset in (1, 2):
        intervention = report[f"offset_{offset}"]
        assert intervention["acquisition"] == original["acquisition"]
        assert intervention["table_sha256"] == original["table_sha256"]
        for before, after in zip(original["events"], intervention["events"], strict=True):
            assert before["owners"] == after["owners"]
            x, y = before["axes"]
            assert after["axes"] == [(x + offset) % 3, y]
            assert all((before[arm] ^ after[arm]) & 1 == 0 for arm in ("raw", "corrected"))
