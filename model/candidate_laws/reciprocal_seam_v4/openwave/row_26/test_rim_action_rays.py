"""Recover the moving rim and momentum origin from direct synthetic rays."""

from math import exp, pi

import numpy as np
from numpy.polynomial.legendre import leggauss

from .test_speed_rays import integrate

KNOTS = (pi / 3, pi / 2, 2 * pi / 3)


def system(u, b):
    def measure(k):
        w = np.arccos((1 + np.cos(k)) / 2)
        v = np.sin(k) / (2 * np.sin(w))
        # Only the path integral enters. Discard the radial reference.
        (m, j), _ = integrate({"k": k, "omega": w}, u, b)
        return np.array([v * m, j])

    x, weights = leggauss(12)
    endpoints = [measure(k)[1] for k in KNOTS]
    rows = []
    for i, (lo, hi) in enumerate(zip(KNOTS, KNOTS[1:])):
        k = (hi + lo) / 2 + x * (hi - lo) / 2
        vm, j = (hi - lo) / 2 * (weights @ np.array([measure(p) for p in k]))
        left, right = endpoints[i : i + 2]
        rows.append([2 * j + hi * right - lo * left, right - left, 3 * vm])
    return np.array(rows)


def test_direct_integrated_flights():
    r = exp(0.17 * 0.25)
    for b in (0, 0.37):
        data = system(0.25, b)
        matrix, targets = data[:, :2], data[:, 2]
        assert abs(np.linalg.det(matrix)) > 0.024
        # Per-entry error after assembling the two equations. The second
        # unknown vanishes here, so the true residual costs eps*(1+r).
        gain = np.linalg.norm(np.linalg.inv(matrix), ord=np.inf)
        assert gain < 172
        eps = 1e-5
        err = gain * eps * (1 + r) / (1 - 2 * gain * eps)
        assert err < 0.00353 and err / (r - err) < 0.0034
        estimate = np.linalg.solve(matrix, targets)
        np.testing.assert_allclose(estimate, [r, 0], atol=1e-10, rtol=0)
        # A wrong lift can refit one radius. It misses the other interval.
        trial = matrix @ [1, pi]
        assert abs(trial[1] * targets[0] / trial[0] - targets[1]) > 0.038
    flat = system(0, 0.37)
    assert abs(flat[:, 1]).max() < 1e-12
    assert abs(flat[:, 0] - flat[:, 2]).max() < 1e-12


def band_mean(lo, hi, b):
    # Integrate the fractional slopes of the measured ray means, without
    # using their angular endpoint values or any radial volume integral.
    nodes, weights = leggauss(8)
    h = 0.0005
    values = []
    for k in (hi + lo) / 2 + nodes * (hi - lo) / 2:
        cal = {"k": k, "omega": np.arccos((1 + np.cos(k)) / 2)}
        rays = np.array([integrate(cal, i * h, b, n=24)[0] for i in (-2, -1, 1, 2)])
        time, angle = np.array([1, -8, 8, -1]) @ np.log(rays) / (12 * h)
        values.append(3 * time - 2 * angle)
    return weights @ values / 2


def test_three_bands_without_momentum_origin():
    k = np.array([pi / 4, *KNOTS])
    w = np.arccos((1 + np.cos(k)) / 2)
    v = np.sin(k) / (2 * np.sin(w))
    matrix = np.column_stack(
        [np.ones(3), -3 * np.diff(w / v) / np.diff(k), -3 * np.diff(1 / v) / np.diff(k)]
    )
    gains = abs(np.linalg.inv(matrix)).sum(axis=1)
    np.testing.assert_allclose(
        gains, [58.318907, 23.229866, 31.705710], atol=1e-6, rtol=0
    )
    for b in (0, 0.37):
        measured = [band_mean(lo, hi, b) for lo, hi in zip(k, k[1:])]
        # V=4πR³∫g x² dx includes the moving rim. The mean lapse slope
        # is 3∫.2(1−x²)(1+.3x²)x² dx = 79/875.
        truth = [12 / 35 + 3 * 0.17, 79 / 875, b * 79 / 875]
        np.testing.assert_allclose(
            np.linalg.solve(matrix, measured), truth, atol=2e-9, rtol=0
        )
