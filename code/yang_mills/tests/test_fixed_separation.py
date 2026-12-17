"""Finite checks of the fixed-distance argument. No tuning from measured data."""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import fixed_separation as fixed


def test_calibration_and_unfitted_bounds():
    b = fixed.bounds()
    delta = F(1, 10**13)
    assert b["coefficient_floor"] == F(5, 432)
    assert b["free_contrast_lower"] > 2 * delta
    assert b["one_site_lag_1_lower"] == 3 * delta / 8
    assert b["one_site_lag_2_lower"] == 9 * delta**2 / 16
    assert b["band_mass_lower_before_momentum_cut"] == 5 * delta / 4


def test_mixed_link_identity_and_false_direction():
    rng = np.random.default_rng(7301)

    def h():
        a = rng.normal(size=8)
        return np.einsum("a,aij->ij", a / np.linalg.norm(a), fixed.BASIS)

    for _ in range(32):
        c = expm(4j * h()) @ h() @ expm(3j * h())
        sq = np.sum(fixed.coefficients(c) ** 2)
        assert sq >= 5 / 432
        assert sq == pytest.approx(fixed.split_norm(c), abs=1e-14)
        matrix = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        assert np.sum(fixed.coefficients(matrix) ** 2) == pytest.approx(
            fixed.split_norm(matrix), abs=1e-13
        )
    # A scalar of the same length violates the lower bound.
    scalar = np.eye(3) / np.sqrt(6)
    assert np.sum(fixed.coefficients(scalar) ** 2) == 0


def test_actual_two_link_differences_and_receipt():
    got = fixed.report()
    saved = json.loads((ROOT / "receipts" / "fixed_separation.json").read_text())
    assert got["scope"] == saved["scope"]
    assert got["bounds"] == saved["bounds"]
    assert got["mixed_coefficient_square"] == pytest.approx(
        saved["mixed_coefficient_square"]
    )
    rows = got["two_link_errors"]
    for row, ref in zip(rows, saved["two_link_errors"], strict=True):
        assert row == pytest.approx(ref, abs=1e-10)
        assert row["separate"] < 1e-10
        assert 0.16 < row["shared"] / row["g"] < 0.18


def test_real_time_inference():
    k = fixed.sine_kernel
    assert quad(k, 0, np.inf)[0] == pytest.approx(2 * np.log(2) / np.pi)
    for t in (1, 3, 20):
        assert quad(k, t, np.inf)[0] <= 3 / (np.pi * t**2)
    for energy in (0.01, 0.5, 2, 11):
        integral, error = quad(k, 0, np.inf, weight="sin", wvar=energy, epsabs=1e-11)
        expected = np.exp(-energy) - np.exp(-2 * energy)
        assert error < 1e-10
        assert integral == pytest.approx(expected, abs=1e-10)
