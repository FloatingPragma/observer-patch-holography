"""Observer costs, maximal openings, and independent two-contact formulas."""

import json
from itertools import accumulate, combinations
from math import hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import cut_opening as co

RECEIPT = json.loads(Path(co.__file__).with_suffix(".json").read_bytes())


def test_replay():
    run = co.report()
    for arm in "NP":
        expected = RECEIPT[arm]
        assert run[arm]["floors"] == expected["floors"]
        np.testing.assert_allclose(
            run.pop(arm)["stops"], expected["stops"], atol=4, rtol=0
        )
    np.testing.assert_allclose(run.pop("control"), RECEIPT["control"], atol=4, rtol=0)
    assert json.loads(json.dumps(run)) == {
        k: v for k, v in RECEIPT.items() if k not in ("N", "P", "control")
    }


def test_cost_envelopes():
    # No colour basis, dynamics, phases or numerical eigenvectors needed.
    for arm, lowers in (("N", 2), ("P", 1)):
        costs = {i: [] for i in range(2, 6)}
        maximal = set()
        for pos in combinations(range(9), 6):
            s = pos[2] - pos[1] + pos[4] - pos[3]
            if s == 5 and tuple(i // 3 for i in pos) == (0, 0, 1, 1, 2, 2):
                maximal.add(pos)
            for neg in combinations(sorted(set(range(9)) - set(pos)), lowers):
                e = list(accumulate((i in pos) - 3 * (i in neg) for i in range(9)))
                u = sum(x * x for x in e)
                assert e[-1] == (0 if arm == "N" else 3)
                centred = sum((x - y) ** 2 for x, y in combinations(e, 2))
                costs[s].append(
                    (
                        u,
                        min(sum((x + f) ** 2 for x in e) for f in range(-9, 10)),
                        centred,
                    )
                )
        assert sum(map(len, costs.values())) == 252
        assert maximal == {(0, 1, 3, 4, 7, 8), (0, 1, 4, 5, 7, 8)}
        floors = [
            [min(x[j] for x in entries) for entries in costs.values()] for j in range(3)
        ]
        assert (
            floors
            == RECEIPT[arm]["floors"]
            == (
                [[12, 12, 12, 13], [12, 12, 12, 13], [92, 92, 92, 116]]
                if arm == "N"
                else [[20, 20, 21, 22], [8] * 4, [68] * 4]
            )
        )


def test_compensated_p_opening():
    e = np.array([1, 2, 2, 2, 3, 4, 1, 2, 3])
    q = np.diff(e, prepend=0)
    assert q[6] == -3 and q.sum() == 3
    w = np.array([[{1: 1, 0: 4, -3: 5}[j] for j in q] + [5]])
    assert co.geometry(w)[1].item()
    assert np.sum((e - 2) ** 2) == 8 and 9 * (e @ e) - e.sum() ** 2 == 68


def test_conditioning_and_held_rates():
    w = 0.0224

    def lower(z):
        assert z > w
        return (sqrt(z * (1 - w)) - sqrt((1 - z) * w)) ** 2

    for arm, opening, tag, gap in (
        ("N", 0.103, 0.033, 0.030),
        ("P", 0.138, 0.044, 0.039),
    ):
        for _, g, t, _, _ in np.array(RECEIPT[arm]["stops"]) / co.UNIT:
            err = 1e-5
            assert g - err > opening and t - err > tag
            assert g + err < 6 * (t - err)
            # Worst-case signed coordinate of the target square-root vector.
            assert (g - err) / 2 - sqrt(3 * (t + err) * (g + err - 3 * (t - err))) > gap
        assert lower(tag) > 0.001
        assert 2 * lower(gap) > 0.0011


def test_fresh_charge_controls():
    def hop(cost):
        r = hypot(pi / 4, cost / 216)
        return (pi * sin(r) / (4 * r)) ** 2

    h = hop(3)
    x, y = (np.array(RECEIPT["control"]) / co.UNIT).transpose(1, 0, 2)
    assert x[0, 0] == 3 and y[0, 0] == 5
    assert (x[:3, -1] == y[:3, -1]).all()
    assert x[2, 0] + 0.74 < y[2, 0] and x[2, 1] + 0.062 < y[2, 1]
    np.testing.assert_allclose(
        [x[2, 2], y[2, 2]], [(1 - h) * (0.5 + h), (1 - h) / 2], atol=1e-9, rtol=0
    )
    np.testing.assert_allclose(
        x[3, 3] - y[3, 3], h * (1 - h) * hop(8), atol=1e-9, rtol=0
    )
    assert x[3, -1] > y[3, -1] + 0.99
