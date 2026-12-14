"""Numerical geodesic replay and independent single-relation perturbation."""

import json
from math import asin, ceil, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import shell_ray as m


def test_bearing():
    out = m.run()
    assert out == json.loads(m.OUT.read_text())
    assert m.F(out["exact"]["required_one_lt"]) == m.F(".993416")
    # The angular margin follows even when the ray direction bound is
    # saturated. Optimize each report's gradient error at that boundary.
    c = 1 / 3700 + 1 / 1467
    assert 2 * 5 * c < 0.098**2
    assert (0.892 - 1 + 113 * c) ** 2 + (1 - (1 - 113 * c) ** 2) < 0.453**2
    assert out["measured_bearing"] is None


def test_actual_rays():
    p = m.matched()
    for h in (0.0, float(m.s.H)):
        rho = float(m.s.RHO)
        dist = float(m.s.D_N)
        phi = asin(float(m.s.ARM) / dist)

        def radial(x):
            return rho * (1 + sqrt(1 - h) * (x - 1 + h * log((x - h) / (1 - h)))) - dist

        r = brentq(radial, 1, 4000)

        def angle(t):
            def arc(y):
                return t / sqrt(1 - h - t * t * y * y * (1 - h * y))

            return quad(arc, 1 / r, 1)[0]

        t = brentq(lambda x: angle(x) - phi, 0.0, 0.001, xtol=1e-17)
        z = sqrt((1 - h / r) / (1 - h))
        bend = phi + asin(t * z / r) - asin(t)
        if not h:
            assert abs(bend) < 1e-15 and z == 1
        else:
            a, b = p["bend_radians"]
            assert 1.235e-8 < a < b < 1.237e-8
            assert a < bend < b and 1.00007963 < z < 1.00007965


def test_one_miss():
    _, panel, _ = m.s.c.records()
    r = json.loads(m.s.c.checked(m.s.c.HERE / "row_28/expansion.json", m.HOME))
    xyz = np.array(r["control"]["supplied_coordinates_milli"]) / 1000
    xyz -= xyz[[4]]
    radius = np.linalg.norm(xyz, axis=1)
    h = float(m.SMALL)

    def inverse_radius(d):
        if d <= 0.998:
            return 1.0
        return 1 / brentq(
            lambda x: 0.998 * (1 + sqrt(1 - h) * (x - 1 + h * log((x - h) / (1 - h))))
            - d,
            1.0,
            8000.0,
        )

    f = 1 - h * np.array([inverse_radius(x) for x in radius])
    tick = np.sqrt(f[0] / f)

    def chord(i, j, g):
        a, b = radius[i], radius[j]
        if a * b == 0:
            return a + b
        angle = np.arccos(np.clip(xyz[i] @ xyz[j] / (a * b), -1, 1))
        assert 0 <= angle <= pi
        return sqrt((a - b) ** 2 + 4 * a * b * np.sin(g * angle / 2) ** 2)

    for g in [1 - 1.5 * h, 1]:
        flips = []
        for i in range(9):
            for j in range(7):
                if i == j:
                    continue
                length = chord(i, j, g)
                if i < 7:
                    k = panel["direct_records"][i][j]
                    n = np.arange(panel["productive_ticks"][i] + 1)
                    at = np.ceil((tick[i] * n + length) / tick[j])
                    assert np.all(at == n + k)
                else:
                    actual = r["receipts"][i - 7]["arrivals"][j]
                    first = ceil(length / tick[j])
                    if first != actual:
                        flips.append((i, j, first, actual))
        assert flips == [(8, 3, 2938, 2939)]
