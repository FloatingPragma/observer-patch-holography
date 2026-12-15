"""Independent perturbed ray and weak-inversion checks for one lag per area."""

import json
from math import atanh, exp, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import one_threshold as o


def perturbed(r, mass, lapse, epsilon, radar=False):
    # Vary the incident sine to hit the same threshold on the deformed arm.
    def metric(y):
        q2 = 1 - y * y
        n = sqrt(q2) * exp(epsilon * (lapse(y) - lapse(o.W)))
        return n, sqrt(q2 - 2 * epsilon * mass(y) / y)

    def cost(y, b, angular=False):
        n, f = metric(y)
        k = sqrt(1 - (b * n / y) ** 2)
        return b * n / (y * y * k * f) if angular else 1 / (n * k * f)

    def distance(end):
        return abs(quad(cost, o.W, end, args=(0,))[0])

    end = r
    if radar:
        label = abs(atanh(r) - atanh(o.W))
        end = brentq(lambda y: distance(y) - label, r - 0.001, r + 0.001, xtol=1e-15)
    lo, hi = sorted((o.W, end))
    time = o.blank(r)[0]

    def residual(b):
        return quad(cost, lo, hi, args=(b,))[0] - time

    b = brentq(residual, 0, 0.2, xtol=1e-15)
    angle = quad(cost, lo, hi, args=(b, True))[0]
    return np.array([end if radar else distance(end), sin(angle / 2) ** 2])


def test_slopes_from_moving_front():
    def bump(y):
        return ((y - o.W) / o.L) ** 2

    for mass, lapse in (
        (lambda _: 1, lambda y: -o.cost(y)),
        (bump, lambda y: bump(y) * o.cost(y)),
        (bump, lambda y: bump(y) * o.c2(y) * o.cost(y)),
        (lambda y: 2 * y, lambda y: y * y),
    ):
        for r in (0.25, 0.28, 0.33, 0.399, 0.46, 0.5):
            t = 1e-6
            direct = (perturbed(r, mass, lapse, t) - perturbed(r, mass, lapse, -t)) / (
                2 * t
            )
            np.testing.assert_allclose(
                direct, o.slopes(r, mass, lapse), rtol=0, atol=2e-9
            )


def test_prefix_inverse_and_mean():
    def mass(r):
        return 1 + r * r

    def lapse(r):
        return 2 * r**3

    def raw(r):
        j, p = o.slopes(r, mass, lapse)
        return np.array([j, -2 * o.B * p / sin(o.blank(r)[1])])

    for r in (0.29, 0.342, 0.401, 0.49):
        step = 1e-5
        dr = (raw(r + step) - raw(r - step)) / (2 * step)
        np.testing.assert_allclose(
            o.invert(r, *dr), [mass(r), lapse(r) - lapse(o.W)], rtol=0, atol=8e-9
        )
        # Hold the radar interval instead. Both the receiver and the impact move.
        t = 1e-6
        prepare = (r, mass, lapse)
        shifted = (
            perturbed(*prepare, t, radar=True) - perturbed(*prepare, -t, radar=True)
        ) / (2 * t)
        j, k = raw(r)
        c = sqrt(o.c2(r))
        expected = [
            -np.sign(r - o.W) * (1 - r * r) * j,
            -sin(o.blank(r)[1]) * (k - c * j) / (2 * o.B),
        ]
        np.testing.assert_allclose(shifted, expected, rtol=0, atol=1e-9)
    for s in (-1, 1):

        def measured(x):
            j, k = raw(o.W + s * o.L * x)
            a, b = o.taps(x, s)
            return -s * (a * j + b * k) * x * o.L

        def exact(x):
            r = o.W + s * o.L * x
            h = 1 - r * r
            return 140 * x**3 * (1 - x) ** 3 * r * r * (6 * r * r * h + 2 * mass(r) / h)

        assert abs(quad(measured, 0, 1)[0] - quad(exact, 0, 1)[0]) < 1e-10


def test_receipt_and_window():
    data = o.report()
    saved = json.loads(o.OUT.read_bytes())
    assert data.keys() == saved.keys()
    assert (
        data["scope"] == saved["scope"]
        and data["source_sha256"] == saved["source_sha256"]
    )
    for key in ("impact", "radii", "eta_strength", "inner_replacement_max_round_trip"):
        np.testing.assert_allclose(data[key], saved[key], atol=1e-14, rtol=0)
    assert data["inner_replacement_max_round_trip"] < 0.321
    for got, want in zip(data["bands"], saved["bands"], strict=True):
        assert got.keys() == want.keys()
        for key in got:
            np.testing.assert_allclose(got[key], want[key], atol=1e-13, rtol=0)
        assert got["blank_round_trip"] < 0.322
        assert got["radial_null_delta_yes"] > 0.0029
        assert got["oblique_null_delta_radial"] > 0.0082
