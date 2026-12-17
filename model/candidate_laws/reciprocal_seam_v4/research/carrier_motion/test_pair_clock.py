"""Checks independent of the marker-speed calculation and choice of clock."""

from fractions import Fraction as F
from math import pi

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm, logm, toeplitz

from . import pair_clock as clock
from .test_motion import saved


def test_triangle_covariance_and_generator():
    # Two triangular windows a distance d >= 3 apart sample a smooth kernel.
    lag = clock.tents(13)
    for d in (3, 6, 11):
        x, w = np.polynomial.legendre.leggauss(32)
        u = np.r_[x - 1, x + 1] / 2
        q = np.tile(w, 2) * (1 - abs(u)) / 2
        exact = -q @ (1 / (d + u[:, None] - u) ** 2) @ q
        assert abs(exact - lag[d]) < 1e-14
    C = toeplitz(lag[:7])
    D, _ = clock.generator(C, np.eye(7))
    assert abs(D - 1j * logm(np.linalg.solve(C, C.conj()))).max() < 1e-9


def test_sine_marker_with_direct_complex_covariance():
    n = 8
    C = np.diag(np.arange(1, n + 1) * pi**2 / 2).astype(complex)
    for i, j in np.ndindex(n, n):
        integral = quad(
            lambda x, i=i, j=j: np.sin((i + 1) * x) * np.cos((j + 1) * x), 0, pi
        )[0]
        C[i, j] -= 1j * pi * (j + 1) * integral
    D = 1j * logm(np.linalg.solve(C, C.conj()))
    for length in (128, 256):
        x = 1 - clock.DELAYS / length
        values = np.sin(np.outer(np.arccos(2 * x - 1), np.arange(1, n + 1)))
        f, g = (values @ D[:, :2]).T
        v = length * ((0.5 - x) * f + g / 4) / (2 * pi * values[:, 0])
        assert max(abs(clock.sine_modes(n, length)[0] - v)) < 1e-8
        probes = {}
        clock.sine_modes(n, length, marks=probes)
        # Direct matrix exponential with no diagonal rephasing.
        at = values[list(clock.DELAYS).index(64)]
        for j, t in enumerate(probes["0"]["optical_labels"]):
            q = at @ expm(D * j * np.log(2) / (2 * pi))
            assert abs(t - length * (q[1] / (4 * q[0]) - 0.5)) < 1e-7


def test_rates_and_finite_alternative():
    raw = clock.make()
    expected = saved("pair_clock")
    for section in ["smooth_modes", "tents"]:
        for n, result in raw[section].items():
            for k, val in result.items():
                np.testing.assert_allclose(
                    val, expected[section][n][k], rtol=1e-6, atol=1e-6
                )
            assert result["longer_ratio"] > result["first_ratio"]
            assert result["margin"] > 0
        assert (
            raw[section]["32" if section == "smooth_modes" else "512"][
                "max_relative_discrepancy"
            ]
            < 0.03
        )
    for section in ["smooth_marks", "four_marks"]:
        for k, rec in raw[section].items():
            if section == "four_marks":
                for key, val in rec.items():
                    np.testing.assert_allclose(
                        val, expected[section][k][key], atol=1e-6
                    )
            else:
                assert rec == expected[section][k]
    observed = raw["smooth_marks"]["32"]
    for cut in ("128", "256"):
        m = observed[cut]["0"]
        assert m["compatible_ratio_order"]
        assert abs(m["interval_fourth_residual"]) < 0.019
        assert abs(m["constant_ratio_fourth_residual"]) > 0.95
        assert abs(m["past_half_line_fourth_residual"]) > 1
        assert m["first_ratio"] > m["second_ratio"] > 0.5
    ctl = observed["half_line_control"]
    assert max(abs(ctl[k] - 0.5) for k in ("first_ratio", "second_ratio")) < 0.0015
    assert not raw["four_marks"]["256"]["compatible_ratio_order"]
    assert not raw["four_marks"]["1024"]["compatible_ratio_order"]
    m = raw["smooth_modes"]["32"]
    assert abs(m["first_ratio"] - 1) < 1e-10 and abs(m["longer_ratio"] - 2.14) < 0.01
    assert abs(m["extrapolated_ratio"] - 3) < 0.015
    assert m["max_relative_discrepancy"] < 0.0028
    # This particular extrapolation is a prediction of the interval law.
    s = clock.DELAYS
    assert np.array_equal(2 * s * (1 - s / 256) - s * (1 - s / 128), s)


def test_three_writes_do_not_decide_the_fourth():
    for r in (F(1, 2), F(3, 4), F(11, 12)):
        past = [1 - r**j for j in range(4)]
        discrepancies = []
        for e in (1, 10, 100, 10**8):
            R = (1 + F(1, e)) / r
            v = (R - r) / (R * (r * R - 1))
            p = [v * R**j / (1 + v * R**j) for j in range(4)]
            finite = [(1 - r) * (t - p[0]) / (p[1] - p[0]) for t in p]
            assert finite[:3] == past[:3]
            assert finite[3] < past[3]
            discrepancies.append(past[3] - finite[3])
        assert discrepancies == sorted(discrepancies, reverse=True)
        assert discrepancies[-1] < F(1, 10**7)


def test_expansion_invariant_from_marks_alone():
    for R in (F(3, 2), F(2), F(11, 10), F(5)):
        for z in (F(1, 2), F(1), F(2), F(10), F(10**5)):
            # Arbitrary optical origin and length.
            p = [z * R**j / (1 + z * R**j) for j in range(4)]
            t = [23 * x - 45 for x in p]
            r = (t[2] - t[1]) / (t[1] - t[0])
            s = (t[3] - t[2]) / (t[2] - t[1])
            d = (1 + r) * (1 + s) - 4 * s
            assert (d + 2 * s) / s == R + 1 / R
            assert (1 - r) * (1 + R) / ((1 + r) * (R - 1)) == 2 * p[1] - 1
            assert 2 * (r - s) / ((1 + r) * d) == 2 * p[1] * (1 - p[1])
            assert r > s > 0
    e = F(1, 1000)
    m = F(1, 2)
    assert 4 * e / ((1 + m - e) * (1 - m - e) ** 2) < F(108, 10000)
