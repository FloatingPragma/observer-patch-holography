"""Noncircular checks for the isolated release and three translated balls."""

import json
from fractions import Fraction as F
from math import cos, log, pi, sin

import numpy as np
import pytest

from . import charge as c


def test_receipt():
    out = c.receipt()
    assert json.loads((c.HERE / "readings.json").read_text()) == out
    assert [z["archived_terminal"] for z in out["named_records"]] == ["D", "C"]
    obs = out["coherent_followup"]
    assert obs["B_launch_layers_AB_BD_columns_ABD"][-1] == [1 / 32, 29 / 32, 1 / 16]
    assert abs(obs["phase_principal_positive"] - pi / 4) < 1e-14


def test_exact_three_home_schedule():
    # Integer real and imaginary numerators. Each pulse costs one factor of two.
    v = np.array([0, 1, 0], dtype=complex)
    for k in range(5):
        i = k % 2
        a, b = v[i : i + 2]
        v *= 2
        v[i], v[i + 1] = (1 - 1j) * a + (1 + 1j) * b, (1 + 1j) * a + (1 - 1j) * b
        if k == 2:
            assert v[1].real ** 2 + v[1].imag ** 2 == 8
    assert np.array_equal(v.real**2 + v.imag**2, [32, 928, 64])
    assert c.shot(1, 0)[2, 1] == pytest.approx((3 - 2 * 2**0.5) / 8, abs=1e-14)
    assert c.shot(1, pi / 4, mark=True)[2, 1] == pytest.approx(3 / 8, abs=1e-14)


def test_resolution():
    # Independent 1/64 absolute errors on transfer and third return.
    a, b = F(31, 64), F(33, 64)
    lo, hi = a**3 + a**2 - F(9, 64), b**3 + b**2 - F(7, 64)
    assert lo > 0
    assert lo**2 / (4 * b**5) > F(54, 100) ** 2
    assert hi**2 / (4 * a**5) < F(90, 100) ** 2
    for f in (0.19, 0.5, 0.76):
        r = (1 - f) ** 3 + f**2 - 2 * (1 - f) ** 1.5 * f * cos(0.77)
        assert abs(c.recover(f, r) - 0.77) < 1e-14


@pytest.mark.parametrize("k", [0, 0.2, 0.7, 1.1])
def test_signed_support(k):
    # Deliberately asymmetric off-axis sources on a three-space of curvature k^2.
    # Transport each ball centre along one geodesic, holding the perturbation fixed.
    radii = [0.18, 0.31, 0.47]
    cosines = [0.73, -0.13, -0.96]
    weights = [1.5, -0.75, 0.45]
    R, h = 1, 0.25

    def prediction(shift):
        total = 0
        for r, a, w in zip(radii, cosines, weights, strict=True):
            if k:
                ckr = cos(k * r) * cos(k * shift) + a * sin(k * r) * sin(k * shift)
                kernel = (ckr - cos(k * R)) / (k * sin(k * R))
            else:
                kernel = (R * R - r * r - shift * shift + 2 * a * r * shift) / (2 * R)
            total += 2 * pi * w * kernel
        return total

    E = c.infer_energy(k, R, h, *map(prediction, [0, h, -h]))
    assert abs(E - sum(weights)) < 1e-12
    assert c.infer_energy(k, R, h, *([log(2)] * 3)) <= 0


def test_ratio_and_first_law():
    assert c.response(0, 1, 0.25)["near_far_ratio"] == pytest.approx(15 / 7)
    assert c.response(0, 1, 0.25)["least_relative_site_error"] == pytest.approx(4 / 11)
    for k in (0, 0.31, 0.85, 1.2):
        for R in (0.77, 0.93, 1.2):
            d = c.response(k, R, 0.23)
            assert d["near_far_ratio"] >= c.response(0, R, 0.23)["near_far_ratio"]
            assert d["integrated_energy_control"] == pytest.approx(
                pi / 4 / d["duration_over_contact_length_if_midpoint_fits"]
            )


def test_traceless_seven_frame_condition():
    T = np.array(
        [
            [6.0, 0.9, -0.2, 0.4],
            [0.9, 2, 0.21, 0.04],
            [-0.2, 0.21, 1, 0.07],
            [0.4, 0.04, 0.07, 3],
        ]
    )
    slopes = []
    for axis in range(3):
        for sign in (-1, 1):
            u = np.zeros(4)
            u[0] = 2 / 3**0.5
            u[1 + axis] = sign / 3**0.5
            slopes.append(float(u @ T @ u))
    assert np.mean(slopes) == pytest.approx(13 * T[0, 0] / 9)
