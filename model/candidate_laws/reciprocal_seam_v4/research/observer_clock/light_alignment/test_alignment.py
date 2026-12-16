"""Check stop recovery without an absolute stop in the fitting routine."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import json

import numpy as np
import pytest

from . import alignment as a, contact, counts
from .__main__ import compare


@pytest.fixture(scope="module")
def data():
    source = json.loads(a.TRACE.read_bytes())
    raw = json.dumps(source, sort_keys=True, separators=(",", ":"))+"\n"
    assert sha256(raw.encode()).hexdigest() == (
        "853ea151ebda468de243ebf7540f8aef6d120d8441285de81dbad7cd3227679d")
    assert source["input_sha256"] == a.INPUT and source["manifest_sha256"] == a.MANIFEST
    return source


@pytest.fixture(scope="module")
def results(data):
    return compare(data)


def test_ordered_and_held(results):
    assert len(results) == 8
    for row in results:
        assert row["wrong_group"] == 0
        for key in ("regular", "decimated"):
            for report in row[key].values():
                assert report["matches"] == 1 and report["correct"]
                assert report["failures"] == 0 and max(report["maximum_micro"]) <= 2
        a0, b0 = row["offsets"]
        regular = row["regular_control"]
        assert regular["possible"] == regular["pooled"] == [((a0, 1), (b0, 1))]
        slow = row["slow_control"]
        phase = slow["left_idle_start"]
        assert min(slow["idle_max_micro"]) > 4
        expected = {((a0+p, 2), (b0+q, 2)) for p in (0, 1-2*phase) for q in (0, 2*phase-1)}
        assert set(slow["possible"]) == set(slow["pooled"]) == expected
        for key in ("original_budget", "intervening"):
            extra = row[key]
            assert extra["margin_half_micro"] > 0
            assert extra["accepted"] == [[((a0, 2), (b0, 2))]]*2


def test_unordered_by_independent_lookup(data, results):
    for group, row in zip(data["groups"], results, strict=True):
        left, middle, right = a.packets(group).tolist()
        pairs = Counter((x+u, y+v) for x, y in left for u, v in right)
        unique = 0
        for x, y in middle:
            hits = sum(pairs[dx-x, dy-y] for dx in range(-3, 4) for dy in range(-1, 2))
            assert hits > 0
            unique += int(hits == 1)
        assert row["unordered"]["both"] == [0, unique, 241-unique]
    totals = np.array([list(r["unordered"].values()) for r in results]).sum(axis=0)
    assert totals[:, 1].tolist() == [7, 30, 1341, 173]


def test_intervening_choice_by_every_pair(data, results):
    for group, row in zip(data["groups"], results, strict=True):
        left, _, right = a.packets(group)
        candidates = row["slow_control"]["possible"]
        a0, b0 = row["offsets"]
        separations = {}
        for n in range(63, 94, 2):
            predictions = [left[144+n+x-a0]+right[144+n+y-b0] for (x, _), (y, _) in candidates]
            separations[n] = min(max(abs(p-q)) for p, q in combinations(predictions, 2))
        assert row["intervening"]["stop"] == max(separations, key=separations.get)
        assert row["intervening"]["margin_half_micro"] >= 3560


def test_fresh_offsets_and_independent_group_shifts(data):
    rng = np.random.default_rng(761)
    for group in data["groups"]:
        record = a.packets(group)
        # Permuting matched triples changes no local conservation test.
        other = record[:, rng.permutation(241)]
        assert np.all(2*abs(other.sum(axis=0)) <= a.TOL)
        assert not np.array_equal(other, record)
        # Try different local origins and either rate with no home IDs.
        for offsets, rate in (((3, 14), 2), ((24, 0), 1)):
            fitted, _ = a.align(*a.windows(record, offsets, rate), [0, 1])
            assert fitted == [((offsets[0], rate), (offsets[1], rate))]
    with pytest.raises(ValueError):
        contact.paired(np.zeros((3, 241, 2), dtype=int))


def test_a_fixed_charge_price_cannot_set_the_scale():
    # Coherent field reference with two field levels and three one-lower words.
    # A shift of the whole one-lower sector gives identical home probabilities.
    rng = np.random.default_rng(193)
    state = np.array([1., 0., 0., 0., 0., 0.], dtype=complex)
    other = state.copy()
    for step in range(16):
        matrix = rng.normal(size=(6, 6))+1j*rng.normal(size=(6, 6))
        h = (matrix+matrix.conj().T)/2
        for vector, offset in ((state, 0), (other, .631)):
            e, v = np.linalg.eigh(h+offset*np.eye(6))
            vector[:] = v @ (np.exp(-1j*e)*(v.conj().T @ vector))
        assert np.max(abs(state*np.exp(-1j*.631*(step+1))-other)) < 1e-12
        assert np.max(abs(abs(state)**2-abs(other)**2)) < 1e-12


def test_finite_counters_and_reservation(data, results):
    replay = counts.run(data, raw=True)
    assert json.loads(json.dumps(replay, allow_nan=False))["max_error_micro"] == 136
    assert counts.error(replay["sufficient"]) <= replay["max_error_micro"] == 136
    high, low = replay["panels"]
    assert high["accepted"] == 794946906882048
    assert (high["error_micro"], low["error_micro"]) == (45, 2796)
    for group, row, measured in zip(data["groups"], results, high["groups"], strict=True):
        x, y = row["offsets"]
        assert measured["regular_fit"] == ((x, 1), (y, 1))
        assert measured["held"] == 16 and measured["slow"] == 4
        assert measured["gap_half_micro"] > 0
        assert measured["remaining"] == [((x, 2), (y, 2))]
        sign = np.asarray(measured["positive"])/high["trials"]*2-1
        assert np.max(abs(2*sign*1e6-a.packets(group))) <= high["error_micro"]
    assert sum(m["regular"] == 1 for m in low["groups"]) == 2
    assert sum(m.get("remaining") is not None for m in low["groups"]) == 1


def test_four_arm_law_and_budget():
    # Sum over the selected arm and yes/no outcome without using the pooled formula.
    chance = np.array([.32, .55, .28, .4])
    signs = np.array([1, -1, -1, 1])
    expected = sum(p if s > 0 else 1-p for p, s in zip(chance, signs, strict=True))/4
    assert abs(expected-(.5+chance @ signs/4)) < 1e-14
    assert counts.error(2**33) <= 136 < counts.error(2**32)
