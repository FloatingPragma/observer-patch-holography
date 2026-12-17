"""Data separation and analytical checks for the local wave comparison."""

import json
from math import comb

import numpy as np

from .bank import FILE, HOLD, stencils
from .cone import RESULT, analyze, contrasts, forecast
from .two import TARGET, sector, verify


def test_records():
    assert analyze() == json.loads(RESULT.read_text())
    assert verify() == json.loads(TARGET.read_text())


def test_hidden_sites_have_no_influence():
    raw = json.loads(FILE.read_text())
    for row in raw["guides"]:
        w = contrasts(row, raw["shots"], 0)

        def predict(row=row, w=w):
            return forecast(row, w, [0.5 + 0.5j, -1j], 1e-4, 1e-6)[
                "predicted_terminal_contrast"
            ]

        clean = predict()
        for t in HOLD[1:]:
            for x, _, _ in stencils(row["order"]):
                w[t, x] += 1e-6 * (1 + 1j)
        assert predict() == clean


def test_local_equation_in_both_directions():
    rng = np.random.default_rng(73)
    # An independent staggered recurrence at every visit on five shuffled open guides.
    for n in (7, 12, 19, 24, 31):
        order = rng.permutation(n - 1)
        height = np.r_[0, np.cumsum(np.sign(np.diff(np.argsort(order))))]
        w = rng.normal(size=n) + 1j * rng.normal(size=n)
        f = {}
        for t in range(15):
            for j in order:
                u, v = w[j : j + 2]
                w[j : j + 2] = [(u + v - 1j * (u - v)) / 2, (u + v + 1j * (u - v)) / 2]
                tau = 2 * t + height[j]
                f[j, tau] = (
                    w[j : j + 2].copy() * 1j ** (-int(j)) * np.exp(1j * np.pi * tau / 4)
                )
        for j, h in enumerate(height[2:-2], 2):
            for t in range(3, 13):
                a = 2 * t + h
                np.testing.assert_allclose(
                    f[j, a + 2] - 2 * f[j, a] + f[j, a - 2],
                    (f[j - 2, a] - 2 * f[j, a] + f[j + 2, a]) / 2,
                    atol=1e-12,
                )


def test_all_filling_and_half_filling_dark_control():
    row = json.loads(FILE.read_text())["guides"][1]
    n = len(row["stations"])
    assert n == 14
    rng = np.random.default_rng(1701)
    for m in [1, 2, 3, 7, 12, 13]:
        _, B = sector(row, m)
        x = rng.normal(size=n) + 1j * rng.normal(size=n)
        x -= x.mean()
        x /= np.linalg.norm(x)
        J = B @ x / np.sqrt(comb(n - 2, m - 1))
        np.testing.assert_allclose(
            B.T @ (abs(J) ** 2),
            ((m - 1) + (n - 2 * m) * abs(x) ** 2) / (n - 2),
            atol=1e-12,
        )
        np.testing.assert_allclose(
            B.T @ J / np.sqrt(len(J)),
            np.sqrt(m * (n - m) / (n * (n - 1))) * x,
            atol=1e-12,
        )
