"""Independent native contacts, free transfer equations and leakage checks."""

import json
from math import cos, pi, sin

import numpy as np
from scipy.linalg import expm

from . import work_cycle as m


def spin(b):
    g = pi / 4
    w = np.hypot(g, b / 2)
    s = g * sin(w) / w
    r = np.sqrt(1 - s**2)
    c = np.exp(-0.5j * b) * (cos(w) + 0.5j * b * sin(w) / w)
    return s, r, 1j * c / r


def test_native_gauge():
    for b in (1 / 36, -1 / 36):
        s, r, d = spin(b)
        for x in range(-5, 5):
            h = np.diag([b * x, b * (x + 1)]) + pi / 4 * np.array([[1, -1], [-1, 1]])
            u = np.diag([d.conjugate(), 1]) @ expm(-1j * h) @ np.diag([1, d])
            u *= np.exp(1j * pi / 4) / 1j
            move = s * np.exp(-1j * b * (x + 0.5))
            expected = [
                [-r * np.exp(-1j * b * x), move],
                [move, r * np.exp(-1j * b * (x + 1))],
            ]
            np.testing.assert_allclose(u, expected, atol=1e-14, rtol=0)


def test_mirror_and_both_defect_sites():
    for b in (1 / 36, -1 / 36):
        s, r, _ = spin(b)
        x = np.arange(-12, 13)
        a = np.zeros(25, complex)
        a[21] = 1
        for j in range(9, 0, -1):
            a[11 + j] = -2 * np.exp(-0.5j * b) * sin(j * b) * a[12 + j] / s - a[13 + j]
        a[:12] = a[:12:-1] * (-1) ** np.arange(12, 0, -1)
        z = np.exp(1j * b * x)
        lft = (1j * z * a - s * np.exp(0.5j * b) * np.roll(a, 1)) / r
        right = (s * np.exp(0.5j * b) * np.roll(a, 1) + r * lft) / z
        left = (-r * a + s * np.exp(-0.5j * b) * np.roll(lft, -1)) / z
        np.testing.assert_allclose(right, 1j * a, atol=1e-13, rtol=0)
        err = abs(left - 1j * lft)
        assert np.array_equal(x[err > 1e-12], [-10, 10])
        np.testing.assert_allclose(err.max(), s * abs(a[21]) / r, atol=1e-13)


def test_native_orders_prices_and_contact():
    for second, delta in ((5, 3), (1, -1)):
        path, trial = m.sector(second)
        assert trial.layers == ((0, 2), (1, 3, 4))
        for w, price in zip(trial.words, trial.electric, strict=True):
            a, b = sorted(
                path.index(i) for i, v in zip(trial.owners, w, strict=True) if v
            )
            assert abs(108 * price - 5 - (b - a) * delta) < 1e-12
        p = spin(delta / 108)[0] ** 2
        stops = m.readings(second)["stops"]
        np.testing.assert_allclose(
            [e["links"] for e in stops],
            [1, 1 + 2 * p, 1 + 2 * p + 2 * p**3],
            rtol=0,
            atol=1e-11,
        )
        # Only two stays on write one permit the C,L exchange at write two.
        # It reverses the order without changing separation or electric price.
        if second == 5:
            rev = (0, 0, 5, 1, 0, 0)
            word = tuple(rev[path.index(i)] for i in trial.owners)
            assert abs(trial.distribution(2)[word] - (1 - p) ** 2 / 2) < 1e-13


def test_receipt_and_budgets():
    row = m.read()
    assert row == json.loads(m.OUT.read_bytes())
    a, b = row["alternating_extension_CL"]
    assert a["outside_times_10pow30"] < 18 * 10**12
    assert b["outside_times_10pow30"] < 17 * 10**4
    assert a["max_signed_debit_times_10pow6"] < 12_087_000
    assert b["max_signed_debit_times_10pow6"] < 24_976_000


def test_neutral_sharp_release_spreads():
    # Only U is live. A half exchange against a vacancy costs no electric change.
    # Integer real and imaginary numerators for the registered neutral block.
    n = 100
    x = [0] * (2 * n + 4)
    y = x.copy()
    x[n + 2] = 1
    for turn in range(n):
        for a in range(turn % 2, len(x) - 1, 2):
            b = a + 1
            x[a], y[a], x[b], y[b] = (
                x[a] + x[b] + y[a] - y[b],
                y[a] + y[b] - x[a] + x[b],
                x[a] + x[b] - y[a] + y[b],
                y[a] + y[b] + x[a] - x[b],
            )
    prob = [u * u + v * v for u, v in zip(x, y, strict=True)]
    assert sum(prob) == 4**n
    moment = sum((j - n - 2) ** 2 * p for j, p in enumerate(prob))
    assert 292908 * n * n * 4**n < moment * 10**6 < 292909 * n * n * 4**n
