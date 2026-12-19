import json
from fractions import Fraction as F
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from . import check


def test_archived_observations():
    saved = json.loads(Path(__file__).with_name("result.json").read_bytes())
    current = check.report()
    assert current["bound"] == saved["bound"]
    m = current["measurements"]
    assert m["comparison_arms"] == 11
    assert m["manifest_sha256"] == saved["measurements"]["manifest_sha256"]
    assert saved["measurements"]["path"] == m["path"]
    for t in ["54", "55"]:
        row = m["steps"][t]
        np.testing.assert_allclose([row["b"], *row["d"]], 1 / 3, atol=1e-12, rtol=0)
    assert 1713.47 < current["bound"]["strict_bound"] < 1713.48


@pytest.mark.parametrize("t,channel", [("54", "b"), ("55", "d")])
def test_bad_calibration_is_rejected(monkeypatch, t, channel):
    rows = check.read.report()
    m = rows[t]["measurement"]
    if channel == "d":
        m["d"][1] -= 1.01e-8
    else:
        m["force"] += 1.01e-8
    monkeypatch.setattr(check.read, "report", lambda: rows)
    with pytest.raises(ValueError, match="margin"):
        check.inputs()


def test_quartic_identity_and_margin():
    a, z, c = check.A, check.Z, check.CHORD
    # Five distinct inputs determine polynomials of degree at most four.
    for u in [75, 91, F("98.55"), 130, 10000]:
        v = u - check.SHIFT
        x = (u * c) ** 2
        raw = z * (x + 2) + check.LOG_FLOOR - (a + 1 / a) * u * check.Q_HI
        margin = raw * (x + F("1.99")) - (z + 1 / z)
        assert margin == sum(w * v**i for i, w in enumerate(check.quartic()))
        assert margin > F("0.035")


def test_near_saturation_by_direct_integration():
    # Reconstruct the weight directly, in linear radius on both intervals.
    profile = check.profile(0.13657084)
    y, a, low = (profile[k] for k in ("y", "multiplier", "low"))
    Y, u = y * y, profile["u"]

    def mu(r):
        if r < y:
            return max(low, r / a)
        return Y / max(low, Y / (a * r))

    scale = u * sqrt(8 * pi * sqrt(3) / 1280)
    for i, (s, t, bend) in enumerate([(1, y, a * low), (y, Y, Y / (a * low))]):
        B = quad(lambda r: mu(r) / r**2, s, t, points=[bend])[0]
        D = quad(lambda r: 1 / mu(r), s, t, points=[bend])[0]
        for value, name in [(B, "b"), (D, "d")]:
            assert abs(value / scale - profile[name][i]) < 1e-11
            assert abs(value / scale - 1 / 3) < 1e-8
    assert float((check.A / check.Z) ** 2) < mu(Y) / mu(1) < 1714
    with pytest.raises(ValueError, match="flight"):
        check.profile(0.137)


def test_floor_with_nonsaturating_or_short_profiles():
    a = float(check.A)
    # Independent numerical integration, including the no-excess case.
    for low, bend in [(0.4, 0.5), (1.1, 2.2), (2.2, 3.1), (8.0, 4.0)]:
        p = max(1.0, a * low)
        assert log(p) < bend

        def integrand(t):
            x = max(low * exp(-t), 1 / a)
            return a * x + 1 / (a * x)

        lhs = quad(integrand, 0, bend, points=[log(p)])[0]
        assert abs(lhs - (2 * bend + p - 1 / p - 2 * log(p))) < 1e-12
