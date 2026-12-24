"""Compare sealed deliveries with the Collider and the two possible first inputs."""

import json
from pathlib import Path

import pytest

from . import opening


@pytest.fixture(scope="module")
def readings():
    archived = json.loads(Path(__file__).with_name("opening.json").read_bytes())
    assert [row["seed"] for row in archived] == list(opening.SEEDS)
    for row in archived:
        # Compare integer transfers across platforms. Analogue bytes enter the seals.
        replay = opening.run(row["seed"])
        assert replay["reading"] == row["reading"]
        for pair in (row["receipts"], replay["receipts"]):
            assert [r["receiver"] for r in pair] == [0, 19]
            assert pair[0]["active_sha256"] == pair[1]["active_sha256"]
            assert all(r["seal"] == row["reading"]["passes"] + 6 for r in pair)
    return [row["reading"] for row in archived]


def test_same_parity_and_reversal_through_stop(readings):
    outside, inside = readings[:2]
    for r in (outside, inside):
        assert r["passes"] == 1
        assert r["odd"] == r["reversals"] == 0
    assert outside["region"] == [1, 1, 1, 1]
    assert inside["region"] == [0, 2, 1, 1]
    assert outside["first"] == {"0-1": [1, 1, 1, 1], "10-11": [2, 0, 1, 1]}
    assert inside["first"] == {"0-1": [0, 2, 1, 1], "10-11": [1, 1, 1, 1]}
    assert outside["strict"] == [[10, 11, 1]]
    assert inside["strict"] == [[0, 1, 1]]


def test_split_pair_reveals_reversal(readings):
    control = readings[2]
    assert control["first"]["0-1"] == [0, 1, 1, 0]
    assert control["reversals"] > 0
    assert control["odd"] >= control["reversals"]


def test_disjoint_routes(readings):
    assert readings[3]["pair"] == [2, 17]
    assert readings[3]["reach"] == [[0, 1, 2, 3, 9], [7, 8, 11, 12, 17]]
    assert readings[3]["passes"] == 9
    assert readings[4]["pair"] == readings[2]["pair"] == [0, 10]
    assert readings[4]["reach"] == [[0, 1, 4, 6], [10, 11, 14, 15, 16]]


def first_pass_meetings(info):
    """Count all 2**30 coin words using only the three appointments at each home."""
    from collections import Counter

    remaining = [list(peers) for peers in info["partners"]]
    loads = info["initial_loads"]
    alive = {(loads.index(0), loads.index(2)): 1}
    for _ in range(30):
        # Choose any ready contact, independently of the simulator's batches.
        i, j = next((i, row[0]) for i, row in enumerate(remaining)
                    if row and remaining[row[0]][0] == i)
        remaining[i].pop(0)
        remaining[j].pop(0)
        after = Counter()
        for (a, b), count in alive.items():
            if {i, j} == {a, b}:
                continue
            for end in (i, j):
                after[end if a in (i, j) else a, end if b in (i, j) else b] += count
        alive = after
    return 2**30 - sum(alive.values())


def test_meeting_probability_depends_on_appointments():
    for seed, expected in zip(opening.SEEDS, (2**30, 2**30, 101 * 2**20, 0, 0), strict=True):
        info = opening.observer.delivered(*opening.law.settle(0, seed), 0, corner_bundle=True)[0]
        assert first_pass_meetings(info) == expected


def test_transfer_signs_at_seal():
    samples = json.loads(Path(__file__).with_name("two_pairs.json").read_bytes())
    assert [row["seed"] for row in samples] == list(opening.TWO_PAIRS)
    signs = []
    for row in samples:
        replay = opening.run(row["seed"], reader=opening.read_two_pairs)
        assert replay["reading"] == row["reading"]
        for pair in (row["receipts"], replay["receipts"]):
            assert [(r["receiver"], r["seal"]) for r in pair] == [(0, 7), (19, 7)]
            assert pair[0]["active_sha256"] == pair[1]["active_sha256"]
        signs.append(tuple(t[2] for t in row["reading"]["transfers"]))
    assert signs == [(-1, 1), (-1, -1), (1, 1), (1, -1)]


def test_signs_at_fixed_appointments():
    """Use the same two contacts and both layer orders. Only the opening changes."""
    from itertools import product

    import numpy as np

    info = opening.observer.delivered(*opening.law.settle(0, 33200), 0, corner_bundle=True)[0]
    visits, order, *_ = opening.appointments(info)
    pairs = [(0, 1), (10, 11)]
    assert all(visits[i][0] == j and visits[j][0] == i for i, j in pairs)
    observed = {}
    for signs in product((-1, 1), repeat=2):
        initial = np.ones(20, dtype=np.uint8)
        for (i, j), sign in zip(pairs, signs):
            initial[i], initial[j] = 1 - sign, 1 + sign
        for reverse in (False, True):
            loads = initial.copy()
            codes = opening.sphere._pass(loads, opening.sphere._layers(order, visits, reverse),
                                         np.full(30, int(reverse), dtype=np.uint8))
            assert np.all(loads == 1) and np.all(codes % 9 == 4)
            assert np.count_nonzero(codes != 40) == 4  # 40 encodes 11 -> 11
            assert tuple(1 - int(codes[i, 0]) // 27 for i, j in pairs) == signs
        observed[signs] = 5 ** int((initial == 1).sum()) * 2**30
    assert set(observed.values()) == {5**16 * 2**30}
    # Both orientations are equiprobable locally before and after selection.
    for axis in range(2):
        for sign in (-1, 1):
            assert sum(m for xy, m in observed.items() if xy[axis] == sign) == 2 * observed[sign, sign]


def test_complete_histories_at_the_first_stop():
    """Compare path multiplicities with the count of disclosed signs."""
    from collections import Counter

    info = opening.observer.delivered(*opening.law.settle(0, 466426), 0, corner_bundle=True)[0]
    _, order, *_ = opening.appointments(info)
    histories = Counter({(tuple(info["initial_loads"]), ()): 1})
    for i, j in order:
        after = Counter()
        for (before, record), count in histories.items():
            total = before[i] + before[j]
            for coin in (0, 1):
                loads = list(before)
                a = total // 2 + coin * (total % 2)
                loads[i], loads[j] = a, total - a
                after[tuple(loads), record + ((a, total - a),)] += count
        histories = after

    assert len(histories) == 329 and sum(histories.values()) == 2**30
    stopped = Counter()
    for (final, outputs), words in histories.items():
        odd = sum(a != b for a, b in outputs)
        assert words == 2 ** (30 - odd)
        if final == (1,) * 20:
            stopped[odd] += 1
    assert stopped == {5: 2, 7: 4, 9: 2, 11: 2}
    assert sum(k * 2 ** (30 - b) for b, k in stopped.items()) == first_pass_meetings(info)
