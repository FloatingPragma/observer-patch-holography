"""Electric splitting on a second apparatus and a hidden constant term."""

import json
from math import acos, acosh, hypot, pi, sin, sqrt
from flint import arb, ctx
import numpy as np

from . import electric_gap as e


def test_registered_settings():
    recap = e.report()
    saved = json.loads(e.OUT.read_bytes())
    packet = json.loads(e.INPUT.read_text())
    assert saved["manifest"] == recap["manifest"] == e.sg.PIN
    assert saved["packet"] == packet["packet"] == e.PIN
    assert len(set(sum([a["holders"] for a in packet["arms"]], []))) == 8
    n = packet["copies"]
    assert n == 2**36
    eps = recap["probability_allowance"]
    for comp, raw, ref in zip(
        recap["comparisons"], packet["arms"], saved["comparisons"], strict=True
    ):
        assert raw["ranks"][1] < min(raw["ranks"][0], raw["ranks"][2])
        np.testing.assert_allclose(
            comp["maximum_fraction"], ref["maximum_fraction"], atol=1e-7, rtol=0
        )
        assert (
            comp["maximum_fraction"][0] < 0.0443
            and comp["maximum_fraction"][1] < 0.0536
        )
        for name in ("calibrated", "free"):
            assert comp[name][0] < 0 < comp[name][1]
        for (f, p, o), trial in zip(raw["hits"], comp["readings"], strict=True):
            g = pi / 4
            d = (2 * f + 3) / 72
            w = hypot(g, d)
            transfer = (g * sin(w) / w) ** 2
            odd = 0.5 - transfer * d / g
            assert abs(transfer - p / n) < eps and abs(odd - o / n) < eps
            assert all(trial["checks"])
            assert trial["signed"][0] < d / g < trial["signed"][1]
            x = (d / g) ** 2
            assert trial["delta"][0] < acos(1 - 2 * transfer * x) < trial["delta"][1]
            assert trial["kappa"][0] < acosh(1 + 2 * x) < trial["kappa"][1]
            assert trial["excess"][0] < 0 < trial["excess"][1]


def test_intercept_recovery():
    # Unequal readings, a changed common gain, and a nonzero parallel offset.
    with ctx.workprec(128):
        a, b, h = arb("1.07"), arb(".01"), arb(".004")
        rows = []
        for x in ("-.057", "-.013", ".019", ".051"):
            r = arb(x)
            rows.append((r, (a * r + b) ** 2 + h * h))
        exact = 0.01**2 + 0.004**2
        for algorithm in (e.polynomial, e.opposite_bound):
            lo, hi = algorithm(rows)
            assert lo <= exact <= hi
        lo, hi = e.polynomial(rows)
        assert hi - lo < 1e-14
        assert sqrt(lo) > 0.01


def test_turn_and_branch_contrasts():
    # Exchanging the two field strengths on just one instrument must fail.
    data = json.loads(e.INPUT.read_bytes())
    spatial = json.loads(e.sg.OUT.read_bytes())
    r = e.report()["comparisons"]
    for row in r:
        for arm in row["readings"]:
            mismatch = 0 if arm["f"] in (-1, -2) else -1
            fake = spatial["profiles"][f"uniform_{mismatch}"]["bounds"]
            assert not e.covers(arm["kappa"], fake["kappa"])
            assert not e.covers(arm["delta"], fake["half_gap"])
    assert data["arms"][0]["holders"][2] == 1370751981
