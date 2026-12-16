"""Check endpoint terms and conditional power readings independently."""

from collections import defaultdict
from fractions import Fraction as F
import json

import pytest

from . import face_variation as fv


def test_measurement():
    saved, fresh = json.loads(fv.OUT.read_text()), fv.report()
    assert fresh["inverse_weights"] == saved["inverse_weights"] == ["1", "1"]
    for row, old in zip(fresh["rows"], saved["rows"], strict=True):
        for key, val in row.items():
            if key in ("rates", "odd_prediction", "odd_held"):
                assert val == pytest.approx(old[key], abs=1e-12, rel=0)
            else:
                assert val == old[key]
        assert min(row["rates"]) > 0.4999
        assert sum(row["rates"]) == pytest.approx(1, abs=1e-13)
        assert row["E2"] == row["t"] - row["u"]
        assert F(row["shift"]) == row["u"]
        assert abs(row["odd_prediction"] - row["odd_held"]) < 1e-13
        ref = fv.bs.trial(row["t"], row["u"], True)
        for k, col in enumerate(zip(*ref["raw_face_pairs"], strict=True)):
            assert F(row["derivative"][k]) == sum(F(b) ** 2 for b in col)
            assert F(row["powers"][0][k]) == F(col[-1]) ** 2
            assert F(row["powers"][1][k]) == (F(col[-1]) + F((-1) ** k, 3)) ** 2
    a, b = fresh["rows"][3:5]
    assert a["rates"] == pytest.approx(b["rates"], abs=1e-13)
    assert a["odd_held"] - b["odd_held"] > 0.0117


def walk(weight, jump):
    """Prescribed currents only. Run a changed coefficient as a math control."""
    bs = fv.bs
    p, labels, e, edges, bk = bs.prepare(0)
    g = p.chart
    f = g.index[bk]
    z = [F()] * len(g.area)
    bs.launch(p, labels, e, z, edges)
    g.area[f] = weight
    x = defaultdict(F)
    s = F()
    b = []
    for k in range(3):
        if k == 2:
            bs.fr.outside.add(e, bk, jump)
            s += 2 * jump * x[bk]
        s += sum(v * v for (a, c), v in e.items() if a < c)
        for d, v in e.items():
            x[d] += v
        e, z = bs.fr.balance.step(g, (e, z))
        s -= sum(9 * area * w * w for area, w in zip(g.area, z, strict=True))
        b.append(-sum(x[d] for d in g.boundary[f]) / 3)
        assert b[-1] == 3 * weight * z[f]
    return s, x, e, b


@pytest.mark.parametrize("jump", [0, -1])
def test_finite_change_needs_the_moving_endpoint(jump):
    s, x, e, b = walk(1, jump)
    t, y, h, c = walk(2, jump)
    end = sum((e[d] + h[d]) * (y[d] - x[d]) for d in set(x) | set(y) if d[0] < d[1])
    cross = sum(v * w for v, w in zip(b, c, strict=True)) / 2
    assert end != 0 and cross > 0
    assert t - s == cross + end
