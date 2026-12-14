"""Predict complex loop transfer from an independent opening."""

import json
import numpy as np
from scipy.linalg import expm
from . import closed_route as c

DOC = json.loads(c.OUT.read_bytes())


def strength(chi):
    return np.sqrt(np.prod([c.t.price(chi, k) for k in (1, 8, 9)]))


def test_history():
    assert c.read() == DOC
    r = np.asarray(DOC["trials"]) / DOC["unit"]
    chi = json.loads(c.t.OUT.read_bytes())["calibration"]["chi"]
    target = strength(chi) * np.exp(3j * np.pi / 4)
    for a, t, b, h, u, d, j in r:
        assert min(a) > 0.0085
        assert np.max(abs(t / a - abs(target) ** 2)) < 2e-9
        assert np.array_equal(t, u) and np.array_equal(b, d)
        assert min(h - j) > 0.0021
        for y, expected in ((h, target), (j, target.conjugate())):
            z = (4 * (b + 1j * y) - (1 + 1j) * (a + t)) / (2 * a)
            assert np.max(abs(z - expected)) < 3e-9
    assert (6 + 0.6) * 1e-8 / (2 * (0.0085 - 1e-8)) < 4e-6
    assert strength(0.00925) - strength(0.00927) < 2e-6


def test_two_orders_and_arbitrary_companion_phases():
    for seq in [(0, -1, 3, 0), (0, 3, -1, 0)]:
        phase = {0: 0.27, 3: -0.4, -1: 0.008}
        for sign in (1, -1):
            ratio = 1
            for x, y in zip(seq[:-1], seq[1:], strict=True):
                matrix = np.diag([x * x, y * y]) / 108 + sign * np.pi / 4 * np.array(
                    [[1, -1], [-1, 1]]
                )
                native = expm(-1j * matrix)[1, 0]
                booked = np.exp(-1j * x * x / 108)
                ratio *= np.exp(1j * (phase[x] - phase[y])) * native / booked
            assert (
                abs(ratio - strength(1 / 108) * np.exp(sign * 3j * np.pi / 4)) < 1e-14
            )
