"""Rebuild every end comparison and the payments with unmonitored visits."""

import json
from math import cos, pi, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from . import paid_survival as s

DATA = json.loads(s.OUT.read_bytes())


def test_prices_and_receipts():
    now = s.run()
    for key in DATA.keys() - {"N", "P", "early"}:
        assert now[key] == DATA[key]
    for side in "NP":
        assert now[side]["floor"] == DATA[side]["floor"]

    def entries(report):
        return [*report["N"]["controls"], *report["P"]["controls"], report["early"]]

    for r, fixed in zip(entries(now), entries(DATA), strict=True):
        for key in ("gap", "prices"):
            np.testing.assert_allclose(r[key], fixed[key], rtol=0, atol=4)
        for a, b in zip(r["visits"], fixed["visits"], strict=True):
            np.testing.assert_allclose(a, b, rtol=0, atol=4)
        prices = [(e + pi / 2 * sum(odd)) / s.UNIT for e, *odd in fixed["visits"]]
        np.testing.assert_allclose(
            prices, np.array(fixed["prices"]) / s.UNIT, rtol=0, atol=4e-9
        )
        for delta, old, fresh in zip(
            np.diff(prices), fixed["receiver"], r["receiver"], strict=True
        ):
            assert old.keys() == fresh.keys()
            for edge in old:
                np.testing.assert_allclose(old[edge], fresh[edge], rtol=0, atol=4)
            plus, minus = sum(8 * (np.array(a) / s.UNIT - 0.5) for a in old.values())
            assert abs((3 * plus - minus) / 2 - delta) < 1e-7


def test_direct_stops():
    # Exponentiate the full price, count occupied positives from scratch.
    for side in "NP":
        g, _ = s.p.f.panel(side)
        words = g.data[0]
        holes = (words == 0).argmax(1)
        left = ((words == 1) & (np.arange(10) < holes[:, None])).sum(1)
        tails = (holes > 0) & (holes < 9) & ((left == 0) | (left == 6))
        assert 5 * tails.sum() == 1080 and (left == 3).sum() == 360
        trials = [
            (i, s.launch(g, i, side), r) for i, r in enumerate(DATA[side]["controls"])
        ]
        if side == "P":
            trials.append((1, s.early(g), DATA["early"]))
        for start, x, r in trials:
            for j, hit in enumerate(r["gap"]):
                blocks = x.reshape(-1, 5)
                p = (
                    np.linalg.norm(blocks[tails]) ** 2
                    + np.linalg.norm(blocks[left == 3] @ g.det) ** 2
                )
                assert abs(p - hit / s.UNIT) < 5e-9
                if j < 4:
                    h = g.generator(s.p.layers(start)[j])
                    assert abs(np.vdot(x, h @ x) - r["prices"][j] / s.UNIT) < 5e-9
                    x = expm_multiply((-1j) * h, x)


def test_sensitivity_and_early_control():
    c = cos(pi / 2**18)
    shift = 2 * sqrt(2 * (1 - c))
    bias = 8 * (1 - c * c)
    assert bias < 1e-8 and shift < 0.000025
    assert (shift * 2 + 0.00001) ** 2 < 1e-8
    assert 199 / 108 + 2.7 * pi / 2 < 6.1
    free = json.loads(s.p.REF.read_bytes())
    eps = 0.001
    for side, low, cap in [("N", 1.877, 0.986), ("P", 1.294, 1.263)]:
        a = s.LOWER[side] * (1 - eps) - s.PENALTY * (2 * sqrt(eps) + 0.000025) ** 2
        assert a > 6.1 * eps
        assert (sqrt(a) - sqrt(6.1 * eps)) ** 2 - bias - 0.00012 > low
        for control in DATA[side]["controls"]:
            assert control["gap"] == [s.UNIT] * 5
        for j, record in enumerate(free[side]):
            a, b, u, v = [
                sum(row[i] * (pi / 2 if k else 1) for k, row in enumerate(record[0]))
                / free["unit"]
                for i in range(4)
            ]
            m = (a + b) / 2
            maximum = m + np.linalg.norm([a - m, u - m, v - m])
            assert maximum + 0.00048 + bias < cap
            if side == "P" and j == 1:
                assert maximum - 0.00048 - bias > 1.261
    early = DATA["early"]
    assert early["gap"][:4] == [s.UNIT] * 4
    assert 0.5662 < early["gap"][4] / s.UNIT < 0.5664
    assert max(early["prices"]) / s.UNIT + 8 * (shift + 1e-5) + bias + 0.00012 < 1.226
