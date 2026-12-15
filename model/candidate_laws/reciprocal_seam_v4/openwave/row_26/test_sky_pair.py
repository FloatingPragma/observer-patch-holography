"""Independent quadratures, oscillator replay and a reversal at fixed electric signal."""

import json
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import sky_pair as s


def test_polarizations_and_norm():
    x, y, z = np.eye(3)
    u, w = np.polynomial.legendre.leggauss(12)
    phi = np.arange(24) * pi / 12
    for axis in (z, x, -z):
        azimuth = np.outer(np.cos(phi), y) + np.outer(np.sin(phi), np.cross(axis, y))
        avg = np.zeros(6)
        for c, a in zip((u + 7) / 8, w / 2, strict=True):
            n = c * axis + sqrt(1 - c**2) * azimuth
            polar = y - (n @ y)[:, None] * (n + axis) / (1 + c)
            magnetic = np.cross(n, polar)
            np.testing.assert_allclose(np.sum(n * polar, axis=1), 0, atol=1e-14)
            np.testing.assert_allclose(np.linalg.norm(polar, axis=1), 1, atol=1e-14)
            avg += a * np.c_[polar, magnetic].mean(axis=0)
        np.testing.assert_allclose(
            avg, 15 / 16 * np.r_[y, np.cross(axis, y)], atol=1e-14
        )
        for band, value in zip(s.BANDS, (35 / sqrt(3), 95 / sqrt(5)), strict=True):
            lo, hi = band
            k = (hi - lo) * u / 2 + (hi + lo) / 2
            area = pi / 2
            packet = np.sqrt(k / (area * (hi**2 - lo**2) / 2))
            measure = area * (hi - lo) * w / 2
            assert abs(measure @ packet**2 - 1) < 1e-14
            electric = avg[1] * (measure @ (k**1.5 * packet)) / (4 * pi**1.5)
            assert abs(electric - value / (64 * pi)) < 1e-14
            assert abs(s.amplitude(band, 0) - electric) < 1e-14


def test_temporal_smearing():
    t, w = np.polynomial.legendre.leggauss(32)
    weights = w * (1 - t**2) ** 2 * 15 / 16
    assert abs(sum(weights) - 1) < 1e-14
    assert abs(weights @ t**2 - 1 / 7) < 1e-14
    for k in (0, 0.03, 0.2, 1, 3, 20):
        assert abs(weights @ np.cos(k * t) - s.window(k)) < 1e-13
    # Independent spectral integral. At x>=K, |15 j2(x)/x²| < 16/x³.
    cutoff = 512
    x = np.arange(cutoff)[:, None] + (1 + t) / 2
    multiplier = 15 * ((3 - x**2) * np.sin(x) - 3 * x * np.cos(x)) / x**5
    integral = (x**3 * multiplier**2) @ (w / 2)
    expected = 6 * pi**2 * s.variance(1)
    assert 0 < expected - integral.sum() < 128 / cutoff**2


def replay(a, b, width, t):
    # Three independent oscillators. The last carries the rest of the sky.
    sigma2 = s.variance(width)
    coeffs = [a, b, sqrt(sigma2 - a**2 - b**2)]
    x = np.diag(np.sqrt(np.arange(1, 22)), 1)
    x += x.T
    m, n, vacuum = [expm(1j * sqrt(2 / sigma2) * g * x)[:2, :2] for g in coeffs]
    psi = np.array([1, 0, 0, t]) / sqrt(1 + t**2)
    return (1 + (vacuum[0, 0] * (psi @ np.kron(m, n) @ psi)).real) / 2


def test_hits_and_phase_erasure():
    data = json.loads(s.OUT.read_text())
    assert data == json.loads(json.dumps(s.report()))
    tau = 3325 / (2048 * pi**2 * sqrt(15))
    assert abs(data["crossed_point_slope"] - tau) < 1e-12
    for row in data["reports"]:
        width = row["half_width"]
        a, b = (s.amplitude(band, width) for band in s.BANDS)
        for i, t in enumerate(data["dial_order"]):
            for j, name in enumerate(("opposite", "crossed", "parallel"), -1):
                p = row["B_minus_x"][name][i]
                assert abs(p - replay(a, j * b, width, t)) < 1e-13
            assert abs(row["E_y"][i] - replay(a, b, width, t)) < 1e-13
            assert abs(row["dephased_E_y"] - s.hit(a, b, width, t, False)) < 1e-13
        diff = row["E_y"][0] - row["E_y"][1]
        assert diff > 1.8e-7
        for gain, word in enumerate(("opposite", "crossed", "parallel")):
            lo, hi = row["B_minus_x"][word]
            assert abs(diff + lo - hi - gain * diff) < 1e-13
        slope = row["crossed_slope_from_hits"]
        assert abs(slope - 2 * a * b) < 1e-10
        assert 0 < 1 - slope / tau < 13 * width**2 / 14
