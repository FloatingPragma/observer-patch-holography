"""Check the angular hold, mapped observer and direct curved-section integral."""

import json
from math import pi, sqrt

import numpy as np
import pytest

from . import shear_cap as c


def test_held_joint_response():
    # Recombine the same 17 finite sign transfers at a new pair of points.
    s = c.shear
    h = s.SIDE
    table, _ = s.response()
    p = h * np.array([1, -1, 1])
    q = h * np.array([0, 1, -1])
    for arm in s.SIGNS:
        observed = s.coincidence(table, p, q, arm)
        assert observed == pytest.approx(arm * 0.003333518491, abs=1e-12, rel=0)
        assert abs(s.coincidence(table, p, q, arm, erase=True)) < 1e-15


def test_curved_against_clock():
    old = json.loads(c.OUT.read_text())
    new = c.report()
    for row, saved in zip(new["comparisons"], old["comparisons"], strict=True):
        for key, value in row.items():
            np.testing.assert_allclose(value, saved[key], rtol=2e-12, atol=1e-22)
        assert row["delay_margin"] > 1 / c.shear.N
        a = row["areal_radius"]
        b = np.array(row["spatial_boost"])
        midpoint = np.array(row["flat_centre"])
        # Derive the half-difference from the original embedding tips.
        t = np.arctanh(a) * np.array([-1, 1])
        m = c.M0 / (np.cosh(t) - np.sqrt(1 + b @ b) * np.sinh(t))
        tips = np.column_stack((m, c.P + (m * np.sinh(t))[:, None] * b))
        np.testing.assert_allclose(tips.mean(axis=0), midpoint, atol=2e-15, rtol=0)
        dt, *dx = (tips[1] - tips[0]) / 2
        radius = sqrt(dt**2 - np.dot(dx, dx))
        assert radius == pytest.approx(row["flat_radius"], rel=3e-14, abs=0)
        projected = c.shear.moving_readout(midpoint[1:], np.array(dx) / radius)
        forecast = (8 * pi**2 / 15) * radius**4 * projected
        assert row["curved_integral"] == pytest.approx(forecast, rel=2e-12, abs=1e-22)
        assert row["predicted"] == pytest.approx(forecast, rel=2e-12, abs=1e-22)
    for r in (old, new):
        assert 4.01127 < r["boost_ratio"] < 4.01128
        assert 0.24991 < r["held_over_first"] < 0.24992
        first, second, held, reverse, rest = r["comparisons"]
        assert second["predicted"] - 4 * first["predicted"] > 5.66e-12
        assert abs(first["predicted"] + reverse["predicted"]) < 1e-22
        assert abs(rest["curved_integral"]) < 1e-22
        assert held["parity_limit"] == pytest.approx(1.09927e-10, abs=1e-15, rel=0)


def test_aperture():
    with pytest.raises(ValueError, match="polynomial"):
        c.cap(1 / 32, 2, 2)
    with pytest.raises(ValueError, match="chart"):
        c.cap(1 / 2, 2, 2)
