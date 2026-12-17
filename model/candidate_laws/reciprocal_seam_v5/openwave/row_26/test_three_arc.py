"""Independent angular integration, sign controls and a change confined to BC."""

import json
from math import acos, sqrt

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

from . import three_arc as t


@pytest.mark.parametrize("h", [-0.04, 0, 0.04])
@pytest.mark.parametrize("m", [-0.05, 0, 0.08])
def test_azimuth_integration(m, h):
    # Choose angles along the path, not inverse radii. Binet's equation has +h.
    q, curvature = 0.73, -0.025
    first, held = 0.167, 0.119
    orbit = solve_ivp(
        lambda phi, y: (y[1], -y[0] + 3 * m * y[0] ** 2 + h),
        (0, first + held),
        [1, -sqrt(q**-2 - 1 + 2 * m + curvature + 2 * h)],
        t_eval=[0, first, first + held],
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
    )
    assert orbit.success
    for gain in (0.7, 13):
        readings = [
            {
                "angle": acos(-q * dx),
                "spacing": gain * sqrt(1 - 2 * m * x - curvature / x**2 - 2 * h / x),
            }
            for x, dx in orbit.y.T
        ]
        out = t.predict(readings, first)
        np.testing.assert_allclose(
            [out[k] for k in ("mass", "linear", "curvature", "impact", "second")],
            [m, h, curvature, q, held],
            atol=1e-10,
            rtol=0,
        )


def test_receipt_and_fixed_reading_stability():
    saved = json.loads(t.OUT.read_bytes())
    replay = t.report()
    assert saved["scope"] == replay["scope"]
    assert len(saved["arms"]) == 9
    for ref, row in zip(saved["arms"], replay["arms"], strict=True):
        for key in ("first", "first_if_zero", "held_second", "held_error"):
            assert ref[key] == pytest.approx(row[key], abs=1e-11)
        for u, v in zip(ref["stations"], row["stations"], strict=True):
            assert u == pytest.approx(v, abs=1e-11)
        assert ref["fit"] == pytest.approx(row["fit"], abs=1e-11)
        assert ref["input"] == row["input"]
        for key, truth in row["input"].items():
            assert abs(row["fit"][key] - truth) < 1e-11
        assert abs(row["held_error"]) < 1e-11
        h = row["input"]["linear"]
        residual = row["first"] - row["first_if_zero"]
        if h:
            assert residual * h > 0 and abs(residual) > 0.0109
        else:
            assert abs(residual) < 1e-12
        data = row["stations"]
        _, a, b = t.ray.ranges(data)
        for shift in (-0.001, 0.001):
            change = t.predict(data, row["first"] + shift)
            dq = change["impact"] - row["fit"]["impact"]
            assert 0 < (1 - a) * dq / shift < 1
            assert abs(change["second"] - row["held_second"]) < 0.0016
        assert b < a < 1


def test_held_gap_discriminates_and_bad_branch():
    data = t.control(0, 0)
    readings = data["stations"]
    _, a, b = t.ray.ranges(readings)
    q = data["input"]["impact"]

    def bc(x):
        # Perturb sin²(beta) only inside BC by a compact C³ bump.
        bump = (4 * (a - x) * (x - b) / (a - b) ** 2) ** 4
        return q / sqrt(1 - q**2 * (x * x - 0.04) - 0.05 * bump)

    shifted = quad(bc, b, a)[0]
    assert shifted - data["fit"]["second"] > 0.003
    with pytest.raises(ValueError, match="branch"):
        t.cubic(readings, 20)
    with pytest.raises(ValueError):
        t.predict(readings, 0.001)
    no_shape = [dict(s, angle=0) for s in readings]
    with pytest.raises(ValueError):
        t.predict(no_shape, data["first"])


def test_exact_held_sensitivity_bound():
    from fractions import Fraction as F

    a, b = F(4, 5), F(3, 5)
    d = 1 + a + b
    q2 = F("0.93") ** 2
    upper = F("1.6") ** 2
    delta = F("0.42")
    # On BC each factor of R has absolute value bounded by 1-b, a-b, a-b.
    dr = (a - b) ** 2 + 2 * (1 - b) * (a - b)
    lo = q2 * (2 * b - 6 * F("0.06") * a**2 - F("0.06"))
    assert lo - max(q2, upper - q2) * dr / d > 0
    assert q2 * (a**2 + F("0.04") * a**3 - F("0.04") + F("0.06") * a) < 1 - delta
    rmax = (1 - b) * (a - b) ** 2 / 4
    assert (1 + upper * rmax / (d * delta)) ** 2 < delta * F("1.56") ** 2
