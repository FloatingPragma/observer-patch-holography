"""Checks using fixed joint measurements and sign-averaged preparations."""

import json
from math import exp, factorial, log, sqrt

import numpy as np

from . import pulse_contrast as c


def test_mode_gain_and_receipt():
    analytic = (2660376064 * log(2) - 1336984542 * log(3) - 374238120) / 21021
    assert abs(c.occupation(8) - analytic) < 1e-9
    assert json.loads(c.OUT.read_text()) == c.report()


def test_right_slope_including_interference_and_loss_outcome():
    rng = np.random.default_rng(98)
    nu = c.occupation()
    a = rng.normal(size=(16, 10)) + 1j * rng.normal(size=(16, 10))
    q = np.linalg.qr(a)[0]
    # The last outcome is an unresolved block, retained on every preparation.
    y = np.diag([-0.3, 0.2, 1.0, 0.6] + [0.1] * 12)
    z = q.conj().T @ y @ q

    def raw(amplitude):
        b = amplitude * sqrt(nu)
        v = exp(-b * b / 2) * np.array([b**j / sqrt(factorial(j)) for j in range(10)])
        return (v @ z @ v).real

    def unsigned(t):
        return (raw(sqrt(t)) + raw(-sqrt(t))) / 2

    def read(v):
        return (v @ z @ v).real

    u, v, w = np.eye(10)[:3]
    pair = (u + w) / sqrt(2)
    anti = (u - w) / sqrt(2)
    d = c.estimate(read(u), read(v), read(pair), read(anti), nu)
    h = 1e-6
    approx = (-3 * unsigned(0) + 4 * unsigned(h) - unsigned(2 * h)) / (2 * h)
    assert abs(d - approx) < 1e-7
    assert abs(d - nu * (read(v) - read(u))) > 0.1

    # For this common record, check each complementary-basis bound.
    def overlap(x, y):
        return abs(q @ x) @ abs(q @ y)

    bx = overlap((u + v) / sqrt(2), (u - v) / sqrt(2))
    bz = overlap(u, w)
    assert abs(read(v) - read(u)) <= 1.3 * bx
    assert abs(read(pair) - read(anti)) <= 1.3 * bz
    assert abs(d) <= c.bound(1.3, bx, bz, nu)


def test_perfectly_recovered_qubit_can_only_share_a_constant_label():
    # X on levels 0 and 1, and Z on levels 0 and 2, on two copies.
    u, v, w = np.eye(3)
    for basis, arms in (
        (
            np.stack([(u + v) / sqrt(2), (u - v) / sqrt(2), w]),
            [(u + v) / sqrt(2), (u - v) / sqrt(2)],
        ),
        (np.eye(3), [u, w]),
    ):
        assert np.isclose(abs(basis @ arms[0]) @ abs(basis @ arms[1]), 0)
    assert c.bound(3, 0, 0, 17) == 0
    assert c.estimate(0.3, 0.3, 0.3, 0.3, 17) == 0
