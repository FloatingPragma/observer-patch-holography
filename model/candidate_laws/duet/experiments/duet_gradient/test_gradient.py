from copy import deepcopy
from math import log

import numpy as np
import pytest

from . import read, run, free
from .candidate import Gradient, duet


def test_preparation_and_two_quiet_receivers():
    rows = read.records()
    assert len(rows) == 1664
    cal, table = read.clocks(rows)
    assert cal[2] == 64 * 4096
    assert 4 * len(table) + 2 <= 100 and len(table) == 16
    assert read.log_change(cal)[0] < 1 / 32 < read.log_change(cal)[1]
    truth = {"zero": 0, "one": 1, "two": 2, "three": 3, "ordinary": 0, "reserve": 1}
    for (arm, sgn), item in table.items():
        w = truth[arm]
        assert w in item["values"] and item["match"]
        assert item["observed"][0] < w / (25 * 32) < item["observed"][1]
    assert [table[arm, None]["n"] for arm in truth] == [65, 56, 81, 64, 64, 64]
    assert [table[arm, None]["values"] for arm in truth] == [
        [0],
        [1],
        [2],
        [3, 4],
        [0],
        [1],
    ]
    assert table["two", None]["observed"][0] > 0
    assert table["three", None]["observed"][0] > 0
    broken = deepcopy(next(r for r in rows if r[0] == "reserve")[4][5])
    next(b for b in broken if b[0] == 3)[3] = "ff"
    with pytest.raises(ValueError):
        read.count(broken, 21)


def test_free_replay_order_and_forecast():
    results = []
    for row in read.records():
        if row[0] == "free":
            if row[1] == 0:
                assert run.sample(("free", 0)) == row
            a, f, d = free.score(row)
            b, g, e = free.score(row, True)
            np.testing.assert_array_equal(f, g)
            np.testing.assert_array_equal(d, e)
            np.testing.assert_allclose(a, b, rtol=0, atol=1e-10)
            results.append(a)
    assert len(results) == 256
    totals = np.sum(results, axis=0)
    np.testing.assert_array_equal(totals[:, :2], [[488, 447], [5158, 4996]])
    assert totals[:, 2].sum() > log(100) and 0 < totals[1, 2] < log(100)


def test_face_release_and_record_order():
    # A synthetic admissible circulation checks the release branch. The
    # marked trial has too few spares to fund this opening.
    sim = Gradient(np.ones(20, int), *run.layout())
    sim.reserve2.fill(6)
    sim.hands[:] = np.eye(5)[4]
    sim.electric[:] = sim.cycles[:, 5]
    sim.energy2 = sim.total()
    sim.check()
    expected = abs(sim.divergence) @ sim.electric**2
    sim.apply(duet.Opportunity("face", 5, 0))
    assert not sim.electric.any()
    np.testing.assert_array_equal(
        sim.divergence @ sim.work, sim.parts * (sim.reserve2 - 6 - expected)
    )
    assert sim.cycles[:, 5] @ sim.work == 0


def test_free_hands_and_one_hop_calibration():
    # Directly check each offer and sign sector without using random outcomes.
    for arm, j in zip(run.SUITES[:4], range(4), strict=True):
        for trial in (0, 1):
            sim = run.opening(arm, trial)
            sim.apply(duet.Opportunity("load", 22, trial))
            assert sim.work[22] == -25 * j
            sim.apply(duet.Opportunity("face", 5, 0))
            assert sim.work[21] == -5 * j
            sim.apply(duet.Opportunity("face", 9, 0))
            assert sim.work[17] == j
            assert np.count_nonzero(sim.electric) == 1
            op = duet.Opportunity("reserve", 17, 1)
            _, replies = sim.compare(op, np.random.default_rng(42))
            p, q = [a["probabilities"][0] for a in replies]
            assert abs(32 * 25 * log(q / p) - j) < 1e-10
