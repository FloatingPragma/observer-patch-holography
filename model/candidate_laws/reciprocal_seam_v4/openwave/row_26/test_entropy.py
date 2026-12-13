"""Analytic checks using stationary spectra, joint perturbations and sharp controls."""

from itertools import product
import json
from math import atanh, cos, hypot, pi, sin

import numpy as np
import pytest

from . import entropy as e

G = pi / 4
X = 1 / 108
W = hypot(G, X / 2)
Z = X / (2 * W)
B = atanh(Z) / W
P = (G * sin(W) / W) ** 2
H = np.array([[G, -G], [-G, G + X]])
IDENTITY = np.eye(2)
R = (IDENTITY - Z * (H - (G + X / 2) * IDENTITY) / W) / 2


def test_replay_and_held_out_mark():
    data = e.read()
    assert data == json.loads(e.OUT.read_bytes())
    assert abs(data["mark_work"] / e.UNIT - X * P) < 2e-12
    for key in ["entropy_slope_from_work", "entropy_slope_from_odd"]:
        assert abs(data[key] / e.UNIT - B * X * P) < 2e-12
    for name, sign in [("low", 1), ("high", -1), ("fair", 0)]:
        expected = [(1 - sign * t * Z**2) / 4 for t in [1, 1 - 2 * P, -1]]
        np.testing.assert_allclose(
            np.array(data["odd_copy_rates"][name]) / e.UNIT,
            expected,
            atol=2e-12,
            rtol=0,
        )
    assert Z**2 * P / 2 > 8.68e-6


def test_filter_from_rates_and_uncertainty():
    weights, z, b = e.fit(P, 4 * P * cos(W) ** 2)
    assert abs(weights @ np.exp(2j * W * np.arange(3))) < 1e-14
    assert abs(z - Z) < 1e-12 and abs(b - B) < 1e-12
    for x, y in product([-1e-8, 1e-8], repeat=2):
        perturbed, _, _ = e.fit(P + x, 4 * P * cos(W) ** 2 + y)
        assert max(abs(perturbed - weights)) < 4e-8
    with pytest.raises(ValueError):
        e.fit(0.5, 1)


def test_six_independent_waits_and_common_clock_control():
    h = np.zeros((64, 64))
    r = np.ones((1, 1))
    for j in range(6):
        h += np.kron(np.eye(2**j), np.kron(H, np.eye(2 ** (5 - j))))
        r = np.kron(r, R)
    vals, u = np.linalg.eigh(r)
    residual = -(u * np.log(vals)) @ u.T - B * h
    assert np.linalg.norm(residual - np.trace(residual) * np.eye(64) / 64) < 1e-12
    # Swapping the two energy labels preserves the common phase.
    lo, hi = np.linalg.eigvalsh(R)
    assert lo * hi > 0.2499
    assert abs(np.exp(2j * W) * np.exp(-2j * W) - 1) < 1e-15


def test_unread_clock_projection_is_stationary():
    weights, _, _ = e.fit(P, 4 * P * cos(W) ** 2)
    low, marked = e.bank((919, 917), weights)
    for ensemble, expected in [(low, R), (marked, (1 - 2 * P) * R + P * IDENTITY)]:
        rho = sum(p * np.outer(v, v.conj()) for p, v in ensemble)
        np.testing.assert_allclose(rho, expected, atol=1e-14, rtol=0)
        assert np.linalg.norm(H @ rho - rho @ H) < 1e-14


def test_switched_readings():
    assert e.junction() == [round(-pi / 2 * e.UNIT), 0]
    g = e.neighbour_phase.arm(False, True)
    a, b = [g._generator(k) for k in g.layers[:2]]
    # The neutral upper has three seats when the colour remains on 919.
    ix = [g.words.index(x) for x in ((0, 1, 4, 0), (4, 1, 0, 0), (0, 1, 0, 4))]
    assert abs((a @ b - b @ a)[ix[0], ix[-1]] - G**2) < 1e-13
    assert all(g.fluxes[j] == (0, 0, 0) for j in ix)
