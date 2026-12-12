"""Tests independent of the ideal acceptance formula and terminal simulation."""

import json
from math import factorial

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import eval_laguerre

from .measure import HERE, H, WEIGHT, aperture, complete, fringe, one_kick, splitter


def test_ports_from_number_words():
    for s in (0.025, 0.041, 0.19, 1.15):
        words = np.arange(1, 39, 2)
        weights = np.array([s ** int(n) / factorial(int(n)) for n in words]) / np.sinh(
            s
        )
        for eta in (1.0, 0.5, 0.05):
            dark = weights @ (1 - eta) ** words
            left = weights @ ((1 - eta / 2) ** words - (1 - eta) ** words)
            np.testing.assert_allclose(
                splitter(s, efficiency=eta),
                [dark, left, left, 1 - dark - 2 * left],
                atol=1e-13,
            )
        for o in (0.0, 0.1, 0.72, 1.0):
            expected = weights @ (words * o * (1 - o) ** (words - 1))
            np.testing.assert_allclose(fringe(s, o), expected, atol=2e-13)


def test_binary_pattern_other_inputs():
    # Integrate in physical displacement radius rather than the bank's variable.
    def pattern(r):
        return r * np.exp(-r * r / 4) * (1 - r * r / 2)

    scale = quad(lambda r: abs(pattern(r)), 0, 20, points=[np.sqrt(2)])[0]
    np.testing.assert_allclose(scale, WEIGHT)
    for n in range(12):
        y = quad(
            lambda r: pattern(r) * np.exp(-r * r / 4) * eval_laguerre(n, r * r / 2),
            0,
            20,
        )[0]
        assert abs(y - int(n == 1)) < 2e-12


def test_missing_kick_by_number_matrices():
    field, (_, _, _, d, *_) = aperture()
    # U = exp(-i g X^2) with X the vacuum-normalized quadrature.
    x = np.diag(np.sqrt(np.arange(1, 56) / 2), 1)
    x += x.T
    amplitudes = []
    for k, v, z in zip(field.k, field.nu, d, strict=True):
        coherent = np.array([z**j / np.sqrt(float(factorial(j))) for j in range(56)])
        amplitudes.append((expm(-1j * H * k / (2 * v) * x @ x) @ coherent)[:2])
    amps = np.array(amplitudes)
    p = sum(
        abs(np.prod(amps[np.arange(3), (np.arange(3) == j).astype(int)])) ** 2
        for j in range(3)
    )
    assert abs(p / np.sinh(np.vdot(d, d).real) - one_kick(field, d)[0]) < 1e-9


def test_every_launch():
    field, cases = complete()
    # Independently count six-cycles from the directed rows of C.
    rows = []
    for j, col in enumerate(field.c.T):
        ends = [a for e, i in zip(field.edges, col, strict=True) if i for a in e]
        if (
            len(ends) == 12
            and len(set(ends)) == 6
            and all(ends.count(a) == 2 for a in ends)
        ):
            rows.extend((j, a) for a in sorted(set(ends)))
    assert rows == [case[:2] for case in cases]
    data = json.loads((HERE / "readings.json").read_text())
    assert rows == [(x["face"], x["station"]) for x in data["level1"]]
    for x in data["level1"] + [data["level202"]]:
        assert x["omitted_return"] < 0.95
        assert min(r["joint_min"] for r in x["banks"].values()) > 0.95
        assert x["banks"]["150"]["quadratures"][1][2] < 0.34
        assert x["banks"]["150"]["quadratures"][2][2] < 0.65
        assert x["half_loss"][0] > 0.49
        assert x["splitter_controls"]["matched"][3] > 0.15
