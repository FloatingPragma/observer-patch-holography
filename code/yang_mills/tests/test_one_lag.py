"""An isolated autocorrelation can pass while a linear combination fails."""

import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from one_lag import ceiling, electric, maxwell_ratio, real_time_lag


def test_joint_and_singular_controls():
    g = np.eye(2)
    t = np.array([[3, 2j], [-2j, 3]]) / 8
    assert ceiling(g, t, 0.5) == pytest.approx(1 / 8)
    assert ceiling(g, np.diag(t.diagonal()), 0.5) < 0
    assert ceiling(g, t, 0.5, eps_g=0.01, eps_t=0.02) == pytest.approx(0.175)
    singular = np.ones((2, 2))
    assert ceiling(singular, singular / 4, 0.5) == pytest.approx(0)
    with pytest.raises(ValueError):
        ceiling(g, np.triu(t), 0.5)


def test_real_times():
    # A positive spectrum, two energies and nonuniform times.
    t = np.linspace(-1, 1, 50001) ** 3 * 32
    a = 0.4 * np.exp(-1j * t) + 0.6 * np.exp(-3j * t)
    value, error = real_time_lag(a, t, 32, 0.7, 1, 2.2, 0)
    assert abs(value - (0.4 * np.exp(-0.7) + 0.6 * np.exp(-2.1))) < error < 0.02
    with pytest.raises(ValueError):
        real_time_lag([1, 1], [0, 0], 1, 1, 1, 1, 0)


def test_vanishing_gap_control():
    for r in (1, 4, 16, 64):
        run = electric(r, 1, 128, 65537)
        assert abs(run["estimate"] - float(Fraction(run["ratio"]))) < run["bound"]
    assert run["estimate"] - run["bound"] > 0.96
    for n in (2, 8, 10**6):
        assert maxwell_ratio(2 * n, 1) > 1 - Fraction(1, n)
