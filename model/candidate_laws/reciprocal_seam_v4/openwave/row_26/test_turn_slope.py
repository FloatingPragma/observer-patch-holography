"""Propagate around a tangency on an explicitly varying geometry."""

from math import sqrt, exp, atan2
import json
import numpy as np
from scipy.integrate import solve_ivp
import pytest
from . import turn_slope as t


def shoot(x, alpha, drive, d, m, drift=0.0):
    # Relativistic local energy with angular momentum x. Initial k=1.
    # Coordinate time changes both coefficients in flight.
    h2 = alpha - 1
    q2 = 1 - x * x
    grad = (d - 2 * m * x * x / q2) / (x * x * q2)

    def f2(s, r):
        return 1 - r * r - 2 * drive * m / r + s * (0.4 - r)

    def ode(s, z):
        r, p, _ = z
        f = f2(s, r)
        df = -2 * r + 2 * drive * m / r**2 - s
        lapse = sqrt(1 - r * r) * exp((drive * grad + s) * (r - x) + 0.6 * s)
        b = -r / (1 - r * r) + drive * grad + s
        mass = h2 + drive * drift * (r - x)
        w = sqrt(f * p * p + (x / r) ** 2 + mass)
        return [
            lapse * f * p / w,
            -lapse
            * (b * w + (df * p * p - 2 * x * x / r**3 + drive * drift) / (2 * w)),
            lapse * x / (w * r * r),
        ]

    def endpoint(end):
        z = solve_ivp(
            ode, (0, end), (x, 0.0, 0.0), rtol=1e-12, atol=1e-15, method="DOP853"
        )
        assert z.success
        r, p, phi = z.y[:, -1]
        return atan2(x / r, sqrt(f2(end, r)) * p), phi

    h = 0.00002
    a, b = endpoint(h)
    c, e = endpoint(-h)
    return (a - c) / (b - e)


def test_varying_geometry():
    for r in t.RADII:
        a = t.match(r)

        def der(alpha, m, d, k=0):
            eps = 1e-4
            return (shoot(r, alpha, eps, d, m, k) - shoot(r, alpha, -eps, d, m, k)) / (
                2 * eps
            )

        for m, d in [(0.2, 0.1), (0.2, 0), (0, 0.1)]:
            assert abs(der(a, m, d) * r**3 / sqrt(1 - r * r) - d) < 3e-7
            observed = [der(p, m, d) for p in t.ALPHAS]
            np.testing.assert_allclose(t.infer(r, *observed), [m, d], rtol=0, atol=2e-6)
        # A spatial gap gradient sends a false positive at zero acceleration.
        x = der(a, 0, 0, 2)
        assert abs(x - r * sqrt(1 - r * r)) < 3e-6


def test_finite_recovery_and_sign():
    r = 0.5
    a = t.match(r)
    d0 = -(r**3)
    for f in (0.7, 0.9, 1.0):
        for d in (-0.15, -0.08, 0, 0.02):

            def angle(b):
                return -f + b * d / (r * f)

            np.testing.assert_allclose(
                t.read(r, *[angle(b) for b in t.ALPHAS]), (f, d), atol=1e-14
            )
            lo = t.minimum(r, a, angle(a), d0)
            assert abs(d - d0 - lo - r * (f + angle(a) / 2) ** 2 / a) < 1e-14
            if lo > 0:
                assert d > d0
    with pytest.raises(ValueError):
        t.read(r, 1, 1)
    with pytest.raises(ValueError):
        t.infer(r, 1, 1, (3, 3))
    with pytest.raises(ValueError):
        t.minimum(r, 0, 1, d0)


def test_targets():
    a = t.report()
    assert json.loads(json.dumps(a)) == json.loads(t.OUT.read_bytes())
    assert (
        a["measured_bearing_slopes"]
        is a["calibrated_eta"]
        is a["measured_mass"]
        is None
    )
    for p in a["pulses"]:
        assert abs(p["stress_E"] - p["entropy_pair_E"]) < 1e-10
        values = []
        for x in p["targets"]:
            r = x["radius"]
            v = x["eta_times_bearing_slope"] * r / sqrt(1 - r * r)
            assert abs(v - x["eta_times_inward"]) < 1e-11
            values.append(v)
        assert values[0] == pytest.approx(4 * values[-1])
