"""Independent finite optical ray evolution for the matched-rim counterexample."""

from math import asin, asinh, atanh, cosh, exp, pi, sinh, sqrt
import json
import numpy as np
from scipy.integrate import quad, solve_ivp

from . import rim_resolution as rr


def test_blank_and_clock_budget():
    table = rr.report()
    assert table == json.loads(rr.OUT.read_bytes())
    for r in table["blank"]:
        radius = r["radius"]
        q = sqrt(1 - radius**2)
        times = np.array(r["half_echo"])
        np.testing.assert_allclose(
            (q * np.sinh(times / (2 * q)) / radius) ** 2, rr.S**2, atol=3e-12, rtol=0
        )
        y = r["flat_ratio"]
        residual = times[1] - y * times[2] - (1 - y) * times[0]
        shift = residual / 2 * np.array([1, -1, 1])
        fit = times + shift
        assert residual > 0 and abs(fit[1] - y * fit[2] - (1 - y) * fit[0]) < 2e-15
        n = r["first_integer_span_over_threshold"]
        assert n - 1 < 2 * np.ptp(times) / residual < n


def test_same_proper_clock_angular_track_and_volume():
    r = rr.replay()
    assert r["area_factor"] > 1.00000019 and abs(r["jacobian_det"]) > 1e-5
    a = atanh(0.5)
    s = rr.S[1::-1]
    # Angular momentum under the nominal incident direction.
    sini = np.sqrt((1 - s * s) / (1 + (s * s) / 3))
    left, h = np.arcsinh(sinh(a) * sini)
    terms = [(left / 2, left / 4, r["inner_coefficient"])]
    for k, (lo, hi) in enumerate(((left, h), (h, a))):
        for i, j in enumerate((0.25, 0.62)):
            terms.append(
                (lo + j * (hi - lo), 0.11 * (hi - lo), r["coefficients"][2 * k + i])
            )

    def profile(x):
        y, z = sinh(x), cosh(x)
        for c, w, v in [*terms, (a, 0.15 * (a - h), 1e-7)]:
            t = (x - c) / w
            if abs(t) >= 1:
                continue
            d = 1 / (1 - t * t)
            g = sinh(a) * v * exp(1 - d)
            slope = -2 * t * d * d / w
            if c == a:
                z += g
                g *= 1 + x - a
            y += g
            z += g * slope
        return y, z

    def density(x):
        return 4 * pi * (profile(x)[0] ** 2 - sinh(x) ** 2) / cosh(x) ** 3

    assert abs(quad(density, 0, a, epsabs=1e-15, limit=150)[0]) < 5e-14
    assert abs((profile(a)[0] / sinh(a)) ** 2 - r["area_factor"]) < 1e-14
    for u, v in zip(s, sini, strict=True):
        b = profile(a)[0] * v

        def eq(t, state):
            f, df = profile(state[0])
            return [state[1], b * b * df / f**3, b / f**2]

        target = 2 * asinh(u * sinh(a))
        speed = sqrt(1 - v * v)
        sol = solve_ivp(
            eq,
            [0, target],
            [a, -speed, 0.0],
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
            max_step=0.0005,
        )
        np.testing.assert_allclose(
            sol.y[:, -1], [a, speed, 2 * asin(u)], rtol=0, atol=5e-12
        )
