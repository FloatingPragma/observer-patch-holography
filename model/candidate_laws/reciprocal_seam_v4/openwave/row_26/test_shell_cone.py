"""Compare integrated observables with direct volumes and geodesics on changing metrics."""

import json
from math import exp, sinh

import numpy as np
from scipy.optimize import brentq

from ...runner import check
from . import shell_cone as c


def test_full_targets_and_orthogonal_failures():
    data = c.report()
    check(data, json.loads(c.OUT.read_text()))
    for row in data["endpoints"]:
        np.testing.assert_allclose(
            row["reconstructed"],
            row["signed_volume_over_4pi_and_newton_per_T"],
            rtol=0,
            atol=1e-13,
        )
        x, y = row["lapse_residual"]
        assert abs(x) < 1e-12 and y > 1
        x, y = row["spatial_residual"]
        assert abs(x) > 0.01 and abs(y) < 1e-12
    assert abs(data["eta_times_T"][1] - 2 * data["eta_times_T"][0]) < 1e-12


def test_unweighted_chord_limit_and_an_unchanged_rim():
    # Exact dS optical chord on one physical sphere.
    r = 0.375
    q = c.q(r)
    p0 = np.array(c.cap.BASE * c.cap.SPLIT, float).ravel()
    dp = np.array(
        c.cap.u.STRENGTH
        * (113 * c.cap.UNIT[0, :] - 75 * c.cap.UNIT[1, :])
        * c.cap.SPLIT
        / 188,
        float,
    ).ravel()
    for t in [1e-4, 1e-5]:
        f = (q * sinh(t / (2 * q)) / r) ** 2
        assert abs(4 * r * r * f / t**2 - 1) < t * t
        raw = f ** np.arange(1, 5)
        assert (
            abs(-(dp @ raw) / (p0 @ raw) - c.selectors()["naive_area_log_slope"])
            < t * t
        )
        for sgn in (-1, 1):
            balanced = sum((p0 + sgn * dp) * np.ones(4)) * f
            assert abs(t * t / (4 * balanced) - r * r) < t * t


def test_moving_radar_labels_versus_finite_proper_volume_and_free_release():
    # Use arbitrary areal and clock distortions, without prescribing the desired force.
    w = c.W
    for a, b in [(0.0, 1.0), (1.0, 0.0), (-0.7, 0.8)]:

        def g(y, a=a):
            return a * (y * y - w * w)

        def lapse(y, b=b):
            return b * (y - w)

        def reported(y):
            return -2 * g(y), lapse(y)

        def local(r, t):
            # y is the blank radius at the addressed radar coordinate x.
            y = brentq(lambda z: z * exp(t * g(z)) - r, 0.21, 0.54, xtol=1e-15)
            # First geodesic acceleration of R at fixed areal launch r.
            accel = (
                exp(t * (g(y) - 2 * lapse(y)))
                * (1 + 2 * t * a * y * y)
                * (y - t * b * c.h(y))
            )
            return y, accel

        def launch(r, t):
            return -r * r * (local(r, t)[1] - r)

        def finite(r, t):
            y = local(r, t)[0]
            volume = c.integrate(
                lambda z: z * z * exp(t * (2 * g(z) + lapse(z))) / c.q(z), y
            )
            force = c.integrate(lambda z: launch(z, t) / (z * c.h(z)) ** 2, r)
            return np.array([volume, force])

        for r in [c.U, 0.31, 0.41, c.V]:
            t = 1e-4
            observed = (
                8 * (finite(r, t / 2) - finite(r, -t / 2))
                - (finite(r, t) - finite(r, -t))
            ) / (6 * t)
            np.testing.assert_allclose(
                observed, c.observe(r, reported), atol=3e-11, rtol=0
            )


def test_integrated_errors_and_a_hidden_interior():
    # The integral of the early-rate kernel is [r²/(2h²)].
    assert c.V**2 / (2 * c.h(c.V) ** 2) == 2 / 9
    assert c.V**3 / (2 * c.q(c.V)) + (c.V - c.W) * c.V**2 / c.q(c.V) < 0.109
    for r in (c.U, 0.29, 0.45, c.V):
        v, a = c.observe(r, lambda x: (np.sin(51 * x), np.cos(73 * x)))
        assert abs(v) < 0.109 + 0.037 and abs(a) < 4 / 9 + 4 / 3

    # One spatial bump with the same lapse and endpoint clocks.
    # No radial or endpoint-only comparison detects the interior change.
    def hidden(r):
        u = (r - c.W) / (c.V - c.W)
        return (u * (1 - u)) ** 2 if r > c.W else 0.0

    for r in (c.U, c.W, c.V):
        assert hidden(r) == 0.0
    assert abs(c.observe(c.V, lambda x: (hidden(x), 0))[1]) > 0.001
