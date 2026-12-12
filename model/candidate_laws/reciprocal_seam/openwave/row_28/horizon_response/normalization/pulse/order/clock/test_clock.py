"""Independent oscillator, phase and exposure checks on the clock comparison."""

import json
from math import cos, sin, sqrt

import numpy as np
from scipy.linalg import expm

from . import read as t


def test_record():
    data = t.read()
    assert data == json.loads((t.HERE / "record.json").read_bytes())
    assert [r["edge"] for r in data["strict"] if r["excess_ss"] == 0] == [7, 31]
    assert data["home"][-1]["common_flag"]["gap"] == 0
    assert data["home"][-1]["active_only_control"]["gap"] > 0.003


def test_two_mode_representation():
    # Independent two-mode Fock calculation. The two successive electric
    # reads require at most two modes on the ground. Keep their commutator.
    _, _, c = t.ground.setup()
    for N in (10, 13):
        a = np.diag(np.sqrt(np.arange(1, N)), 1)
        x = a + a.T
        p = 1j * (a.T - a)
        first = np.eye(N)
        for v, cov, delta in t.moments(c):
            if v == 0:
                continue
            one = sqrt(v) * x
            two = (cov * x + delta * p / 2) / sqrt(v)
            rest = sqrt(v - (cov**2 + delta**2 / 4) / v) * x
            phase = np.exp(-1j * t.THETA)
            d = phase * expm(-1j * one)
            second = phase * expm(-1j * two)
            r = expm(-1j * rest)
            _, records, _ = t.probabilities(v, cov, delta)
            for key, expected in records.items():
                s, u = [1 if z == "S" else -1 for z in key]
                psi = ((first + s * d) / 2)[:, 0]
                out = (
                    np.outer(psi, first[:, 0]) + u * np.outer(second @ psi, r[:, 0])
                ) / 2
                assert abs(np.vdot(out, out).real - expected) < 1e-13


def test_four_shifts_needed_for_one_undisturbed_terminal_effect():
    # A positive unsharp effect passes the first three geometric weights.
    h = t.THETA
    r = cos(h / 2) ** 2
    m = 0.5
    b = m * ((r + 1 / r) / 2 - 1) / (cos(h) - 1)
    a = m - b
    d = m * (r - 1 / r) / (2 * sin(h))
    assert 0 < a - sqrt(b * b + d * d) < a + sqrt(b * b + d * d) < 1

    def f(n):
        return a + b * cos(n * h) + d * sin(n * h)

    for n in (-1, 0, 1):
        assert abs(f(n) - m * r**n) < 1e-14
    gap = f(2) - m * r * r
    assert abs(gap) > 5e-6
    assert abs(gap - m / r * (1 - r) * ((r - 1) ** 2 + 2 * r * (1 - cos(h)))) < 1e-14


def test_repeated_arms_and_signed_ticks():
    for entry in t.bridge():
        arm = entry["orientation"]
        assert abs(2 * entry["single"] - 1 - cos(t.THETA)) < 2e-12
        assert abs(2 * entry["quadrature"] - 1 - arm * sin(t.THETA)) < 2e-12
        assert entry["repeated"] - entry["unread_middle"] > 0.003
    # At the same commit count, same and changed phase give unequal
    # survival counts but together keep every trial.
    _, _, c = t.ground.setup()
    for v, z, delta in t.moments(c):
        r, word, gap = t.probabilities(v, z, delta)
        assert abs(word["SS"] + word["SC"] - r) < 1e-14
        assert abs(word["CS"] + word["CC"] - (1 - r)) < 1e-14
        assert r > 0.99
        if delta:
            assert gap > 1 / 8000
