"""Calibration without the field input, plus the small-gap and high-field controls."""

import json
from math import asin, cos, hypot, pi, sin

import numpy as np
import pytest
from flint import arb, ctx

from . import gap_floor as gf
from . import wave


def test_two_home_inversion_and_held_count():
    new = gf.report()
    stored = json.loads(gf.OUT.read_text())
    assert new["manifest_sha256"] == stored["manifest_sha256"]
    assert new["receivers"] == stored["receivers"] == [1597150790, 1597150796]
    for row, old in zip(new["rows"], stored["rows"], strict=True):
        for key in ("tag", "other", "contrast", "field", "exterior"):
            assert row[key] == old[key]
        for key in ("rates", "inferred"):
            assert row[key] == pytest.approx(old[key], rel=0, abs=1e-12)
        r, a = row["rates"], row["inferred"]
        q = row["contrast"]
        d = abs(q * (2 * row["field"] + q)) / 216
        g = pi / 4
        s = hypot(d, g)
        assert abs(a["exchange"] - g) < 1e-13
        assert abs(a["abs_d"] - d) < 1e-13
        assert abs(a["forecast7"] - r["odd7"]) < 1e-12
        target = 2 * asin(cos(s) * sin(d / 2) + d * sin(s) / s * cos(d / 2))
        assert abs(target - a["gap"]) < 1e-13
        assert a["hop"] > 0.49
        assert abs(a["hop"] * (1 - a["hop"]) / 3 - r["copied4"]) < 1e-13
        assert r["copied4"] > 0.08
        if d == 0:
            assert q == 4 and row["field"] == -2 and r["odd4"] < 1e-30
        else:
            assert a["gap"] > 0.01160986 and r["odd4"] > 5.5e-6


def test_gap_floor_and_detection_margin():
    with ctx.workprec(128):
        g = arb.pi() / 4
        smax = (g**2 + arb(1) / 16).sqrt()
        assert smax < 0.83
        assert (g * smax.sin() / smax) ** 2 < arb(49) / 100
        # Lower bound for the derivative of cos(s)sin(d/2)+d sinc(s)cos(d/2).
        assert smax.cos() * (arb(1) / 8).cos() / 2 - arb(3) / 64 > 0
        for price, lo, hi in [
            (1, "0.01160986", "0.01160987"),
            (3, "0.03482874", "0.03482875"),
        ]:
            d = arb(price) / 216
            s = (g**2 + d**2).sqrt()
            y = s.cos() * (d / 2).sin() + d * s.sin() / s * (d / 2).cos()
            assert arb(lo) < 2 * y.asin() < arb(hi)
        assert 2 * (arb(49) / 100 / 216 / g) ** 2 / 3 > arb("0.0000055")


def test_contrast_sign_and_shared_guide():
    reg = wave.registration()
    for f in [-1, 0]:
        _, ext, turn = gf.guide(reg, 5, 4, f)
        old = wave.Guide(reg, f)
        assert ext == old.exterior
        np.testing.assert_allclose(
            turn, old.steps[0] @ old.steps[2] @ old.steps[1], rtol=0, atol=1e-13
        )
    # Reversing the interior price gradient leaves these two binary tests blind.
    a = gf.observe(gf.guide(reg, 5, 1, -1)[2])
    b = gf.observe(gf.guide(reg, 5, 1, -3)[2])
    assert a == pytest.approx(b, rel=0, abs=1e-13)
