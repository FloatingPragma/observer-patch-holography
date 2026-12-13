"""Independent checks of polarization on the balanced guides."""

import json
from pathlib import Path
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import extent as e
from . import extent_inverse

DATA = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())


def test_receipt_and_loss_of_phase():
    check(e.read(), DATA)
    for n in (4, 8, 12):
        p = e.replies(n, DATA["chart"])
        assert np.max(abs(p[:, 0] - p[:, 1])) > 0.01
        # Both position distributions become the identical uniform mixture.
        with pytest.raises(ValueError, match="Incomplete"):
            extent_inverse.infer(np.zeros((4 * n + 1, n - 1)))
        c = DATA["guides"][str(n)]
        assert c["inverse"]["rate_error_bound"] < 0.04
        assert c["last_changed"]["rate_error_bound"] < 0.04
        assert c["first_shift_error"] > 0.12
        assert c["inverse"]["held_error"] < 1.0e-12
        assert c["last_changed"]["held_error"] < 1.0e-12
        assert np.max(c["response"]["error"]) < 13700


def test_all_signed_launch_divergences():
    chart = DATA["chart"]
    for n in (4, 8, 12):
        for lower in range(n):
            q = np.zeros(80, dtype=int)
            for i, j, v in chart["exterior"]:
                q[i] += v
                q[j] -= v
            path = chart["holders"]
            for k in range(1, len(path)):
                s = 2 if lower >= k else -2
                q[path[k - 1]] += s
                q[path[k]] -= s
            expected = np.zeros_like(q)
            expected[path] = 1
            expected[path[lower]] = -3
            for holder, v in chart["exterior_charges"]:
                expected[holder] = v
            np.testing.assert_array_equal(q, expected)


def sweep(n, order, rate):
    f = np.eye(n, dtype=complex)
    for j in order:
        t = (1 - np.exp(-2j * rate[j])) / 2
        u, v = f[j].copy(), f[j + 1].copy()
        f[j] += t * (v - u)
        f[j + 1] += t * (u - v)
    return f


def direct(n, order, rate):
    f = sweep(n, order, rate)
    v = np.ones(n) / np.sqrt(n)
    w = e.signs(n) / np.sqrt(n)
    w = w - np.outer(v, v @ w)
    # Full inverse at zero frequency. Includes every input cut.
    z = np.linalg.solve(np.eye(n) - f + np.outer(v, v), f @ w)
    return 2 * np.imag(w.T @ z)


@pytest.mark.parametrize("n", [3, 4, 5, 8, 12])
def test_rates_and_order(n):
    rng = np.random.default_rng(11 + n)
    rates = rng.uniform(0.42, 1.0, n - 1)
    inv = np.empty((n - 1, n - 1))
    for i in range(1, n):
        for j in range(1, n):
            inv[i - 1, j - 1] = 2 * min(i, j) * (n - max(i, j)) / n
    k = np.arange(1, n) * pi / n
    for _ in range(3):
        order = rng.permutation(n - 1)
        r = direct(n, order, rates)
        np.testing.assert_allclose(
            r, -2 / n * inv @ np.diag(1 / np.tan(rates)) @ inv, atol=2e-12, rtol=0
        )
        f = sweep(n, order, np.full(n - 1, pi / 4))
        actual = np.sort(-np.angle(np.linalg.eigvals(f)))[1:]
        expected = pi / 2 - 2 * np.arcsin(np.cos(k) / np.sqrt(2))
        np.testing.assert_allclose(actual, expected, atol=1.0e-13, rtol=0)


@pytest.mark.parametrize("n", [4, 8, 12])
def test_detector_without_frequency_inputs(n):
    order = np.argsort(DATA["chart"]["priorities"][: n - 1], kind="stable")
    r = DATA["guides"][str(n)]
    first = direct(n, order, np.full(n - 1, pi / 4))[:, 0]
    for mode in (r["inverse"]["integrated"], r["response"]["by_link"]):
        np.testing.assert_allclose(mode, first, atol=1.0e-11, rtol=0)
    # Reconstruct the detector from the rounded archived terminal differences.
    y = np.array(r["terminal_difference"]) @ e.signs(n)
    decoded = extent_inverse.infer(y)
    np.testing.assert_allclose(decoded["rates"], pi / 4, atol=1.0e-6, rtol=0)
    h = np.array(r["neutral_sum"])
    half = np.array(decoded["measured_angles"]) / 2
    inferred = (np.cos(half) - 1 + h) / np.sin(half)
    np.testing.assert_allclose(
        -2 * inferred / n / h**2, r["response"]["modes"], atol=2e-7, rtol=0
    )
    # Simulated charges from independent pair rotations.
    f = sweep(n, order, np.full(n - 1, pi / 4))
    u = np.ones(n, dtype=complex)
    u[0] = 1j
    v = u.conj()
    for row in y:
        u, v = f @ u, f @ v
        np.testing.assert_allclose(
            (abs(u) ** 2 - abs(v) ** 2) @ e.signs(n) / n, row, atol=1.0e-12, rtol=0
        )


def phase(profile, rates, layers, amount):
    n = len(profile) + 1
    price = np.diag(((2 * e.signs(n) + amount * profile) ** 2).sum(axis=1) / 108)
    f = np.eye(n)
    for group in layers:
        h = price.copy()
        for j in group:
            h[j : j + 2, j : j + 2] += rates[j] * np.array([[1, -1], [-1, 1]])
        f = expm(-1j * h) @ f
    angles = -np.angle(
        np.linalg.eigvals(f) * np.exp(1j * len(layers) * 4 * (n - 1) / 108)
    )
    return angles[np.argmin(abs(angles))]


@pytest.mark.parametrize("n", [4, 8, 12])
def test_stationary_curvature(n):
    sec, _, order = e.setup(n, DATA["chart"])
    layers = [order[list(active)] for active in sec.layers]
    _, _, q = e.ruler(n, DATA["chart"])
    r = DATA["guides"][str(n)]
    for h, ratio in zip(q.T, r["weak_ratio"], strict=True):

        def difference(z):
            def f(a):
                return phase(h, np.full(n - 1, pi / 4), layers, a)

            return (f(z) + f(-z) - 2 * f(0)) / z**2 * 108 / (2 * len(layers))

        predicted = (4 * difference(0.0005) - difference(0.001)) / 3
        assert abs(predicted - ratio) < 1.0e-6
