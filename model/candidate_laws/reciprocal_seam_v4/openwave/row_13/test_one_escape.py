"""One fractional split. Full charge enumeration, saturating layouts and two free stops."""

import json
from pathlib import Path

import numpy as np

from . import escape_work as escape

ROOT = Path(__file__).parent
FLOOR = {"N": 12, "P": 11}
GAP = 160


def direct(x, q):
    # Actual nine occupied positions, with a charge through each of the 455 cuts.
    charges = np.zeros(456, dtype=int)
    charges[x] = q
    s = charges.cumsum()[:-1]
    length = np.diff(x) - 1
    fractional = s[x[:-1]] % 3 != 0
    total = length[fractional].sum()
    rungs = ((s - q.sum()) ** 2).sum()
    return s.sum(), rungs, total


def test_base_and_fractional_cuts():
    for side, b in FLOOR.items():
        charge = 3 if side == "P" else 0
        costs = []
        for q in escape.orders(side):
            assert q.sum() == charge
            x = np.arange(447, 456)
            s, rungs, d = direct(x, q)
            base = rungs + 2 * charge * s - 455 * charge**2
            costs.append(base)
            assert base >= b and d == 0
            for rank, value in enumerate(q.cumsum()[:-1], 1):
                moved = x.copy()
                moved[:rank] -= 1
                m, r, d = direct(moved, q)
                assert m - s == value and d == int(value % 3 != 0)
                assert r + 2 * charge * m - 455 * charge**2 - base == value**2 >= d
        assert len(costs) == 252 and min(costs) == b


def limits(v):
    a, b, x, y = v
    mid = (a + b) / 2
    radius = np.linalg.norm([a - mid, x - mid, y - mid])
    return np.array([mid - radius, mid + radius])


def test_free_records_and_matched_control():
    src = json.loads((ROOT / "release_gap.json").read_bytes())
    bill = json.loads((ROOT / "escape_work.json").read_bytes())
    assert src["stops"] == [0, 7]
    assert src["survey_units"] == bill["scale"] == 10**12
    bands = {
        "N": [(10.217, 11.395), (11.261, 12.748)],
        "P": [(43.277, 76.500), (44.129, 77.585)],
    }
    for side, b in FLOOR.items():
        charge = 3 if side == "P" else 0
        for t, name in enumerate(("incoming_S", "free_S")):
            energy = np.array(src["records"][side][t]["electric"]) / 1e12
            s = np.array(bill[side][name]) / 1e12
            excess = 108 * energy + 2 * charge * s - 11 * charge**2 - b
            lo, hi = limits(excess)
            lower, upper = bands[side][t]
            assert lower < lo - 5e-6 < upper and lower < hi + 5e-6 < upper
        assert (
            list(src["records"][side][1]["electric"])
            == bill[side]["free_G_minus_444_prefix"]
        )
        assert (GAP - hi - 5e-6) / 108 > (1.3634 if side == "N" else 0.7631)
        q = np.array(
            [1, -3, 1, 1, 0, 1, 1, -3, 1]
            if side == "N"
            else [1, -3, 1, 1, 0, 0, 1, 1, 1]
        )
        for k, expected in enumerate(limits(s)):
            a = []
            for rank in (3, 1):
                x = np.arange(447, 456)
                x[:rank] -= GAP
                x[:4] -= k
                assert not ({45, 46} & set(x))
                moment, rungs, d = direct(x, q)
                assert rungs + 2 * charge * moment - 455 * charge**2 == d + b
                assert d == GAP and escape.read(x, q)[2] == 0
                a.append(moment)
            assert a[0] < expected < a[1]
