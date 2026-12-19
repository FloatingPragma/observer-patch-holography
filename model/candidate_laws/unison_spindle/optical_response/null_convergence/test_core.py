"""Check the compressed shell by physical-radius quadrature and connection components."""

from fractions import Fraction as F
import json

import numpy as np
import pytest
from scipy.special import roots_legendre

from .. import test_radar
from . import bounds, core, test_bounds


def test_interval_and_scaling():
    stored = json.loads((bounds.HERE / "core.json").read_text())
    assert core.run() == stored
    assert list(stored["wall_cuts_checked"].values()) == [4] * 4
    assert stored["null_coefficients"] == ["2959/96", "2102907"]
    assert stored["volume_change_floor"] == "859/737280"
    assert stored["protected_duration_over_L"] == "1"
    for h in (F(0), F(1, 2), F(9, 10), F(999, 1000)):
        data = core.certificate(h)
        assert F(data["volume_change_floor"]) == (1 - h) * F(859, 368640)
        assert F(data["protected_duration_over_L"]) == 2 * h
    for h in (F(-1, 10), F(1)):
        with pytest.raises(ValueError):
            core.certificate(h)


def test_cuts_and_integrated_volumes():
    # Integrate in u, directly including the core.
    knots = np.array([0, 0.5, 0.85, 0.98, 0.999, 0.9999, 1])
    x, w = roots_legendre(64)
    h = np.diff(knots)[:, None] / 2
    u = (knots[:-1, None] + h * (1 + x)).ravel()
    mask = u > 0.5
    p = np.zeros((2, len(u)))
    p[:, mask] = np.exp(np.outer([13, 3072], 1 - 1 / (2 * u[mask] - 1)))
    for _, area, degrees, _ in test_radar.skies():
        target = (1 / (9 * degrees.sum(axis=1))) @ area
        for direction in (-1, 1):
            A = np.linspace(1 / 6, 5 / 24, 4)[::direction]
            B = 1 - target - A
            W = u**2 - np.column_stack([A, B]) @ p
            assert np.all(W[:, ~mask] == u[~mask] ** 2)
            assert np.all(W >= u**2 / 9)
            np.testing.assert_allclose(1 - A - B, target)
            volume = 3 * W @ (h * w).ravel()
            np.testing.assert_allclose(3 * W[:, :64] @ (h * w)[0], 1 / 8)
            assert min(-direction * np.diff(volume)) > 859 / 737280


def test_curvature_components():
    theta, phi = 0.91, 1.84
    # The cutoff, like any interior core point, has flat first and second jets.
    for u in (0.13, 0.5):
        R = test_bounds.ricci(
            u**2, np.array([0, 2 * u, 0, 0]), np.diag([0, 2, 0, 0]), theta
        )
        np.testing.assert_allclose(R, 0, atol=1e-11)
    L = test_radar.saved("radar")["L"]
    n = np.array(np.meshgrid(*[[-1, 0, 1]] * 3)).reshape(3, -1).T
    n = n[np.any(n, axis=1)]
    n = n / np.linalg.norm(n, axis=1)[:, None]
    # Check off-cut samples in the shortest interval, where time derivatives
    # can be largest. The analytic inequality covers the whole chart.
    duration = 11.5 / L
    for key, data in test_radar.saved("sampling")["cases"].items():
        if not key.startswith("L3-"):
            continue
        q, g, H = [
            np.stack(vals)
            for vals in zip(
                *(
                    test_bounds.cut(data[i]["parity"]["coeff"], theta, phi)
                    for i in bounds.CUTS[:2]
                ),
                strict=True,
            )
        ]
        for x in (0.2, 0.5, 0.8):
            z = x**3 * (10 - 15 * x + 6 * x**2)
            f = np.array([1 - z, z])
            r = np.array([-1, 1]) * (30 * x**2 * (1 - x) ** 2 / duration)
            a = np.array([-1, 1]) * (60 * x * (1 - x) * (1 - 2 * x) / duration**2)
            for sign in (1, -1):
                A = np.linspace(1 / 6, 5 / 24, 4)[::sign][:2]
                coeff = np.column_stack([A, 1 - q - A])
                for u in (0.83, 0.98, 0.9998, 1.0):
                    s = 2 * u - 1
                    j = np.array([13, 3072])
                    p = np.exp(j * (1 - 1 / s))
                    dp = 2 * j * p / s**2
                    ddp = 4 * j * (j - 2 * s) * p / s**4
                    W = u**2 - f @ coeff @ p
                    d = np.array(
                        [-r @ coeff @ p, 2 * u - f @ coeff @ dp, *(f @ g * p[1])]
                    )
                    dd = np.empty((4, 4))
                    dd[0, 0] = -a @ coeff @ p
                    dd[0, 1] = dd[1, 0] = -r @ coeff @ dp
                    dd[1, 1] = 2 - f @ coeff @ ddp
                    dd[0, 2:] = r @ g * p[1]
                    dd[1, 2:] = f @ g * dp[1]
                    dd[2:, :2] = dd[:2, 2:].T
                    dd[2:, 2:] = np.tensordot(f, H, axes=1) * p[1]
                    tensor = test_bounds.ricci(W, d, dd, theta)
                    diag = np.array([-1, 1, W, W * np.sin(theta) ** 2])
                    k = np.column_stack([np.ones(len(n)), n / np.sqrt(diag[1:])])
                    curvature = np.sum(k * (k @ tensor), axis=1)
                    assert min(curvature) * W * s**4 >= [2959 / 96, 2102907] @ p
                    energy = tensor[0, 0] + (np.diag(tensor) @ (1 / diag)) / 2
                    flux = np.linalg.norm(tensor[0, 1:] / np.sqrt(diag[1:]))
                    assert energy >= flux
