"""Intrinsic gluing, conservation, displaced apertures and a signed field check."""

import numpy as np

from .region import ETA, SOUTH, check, divergence, response


def test_displaced_ball_changes_sign():
    result = check()
    for i in (0, 1):
        for index, sign in ((2 + i, 1), (4 + i, -1)):
            value, radius, _ = result["ray"][index]
            assert value * sign > radius
            value, radius, _ = result["mixture"][index]
            assert value > radius


def test_projected_conservation_and_gluing():
    v = np.array([0.5, 0.2, -0.3])
    s = np.sqrt(1 - v @ v)
    for w in (np.zeros(3), np.array([0.25, -0.5, 0.8])):
        gamma = np.sqrt(1 + w @ w)
        m = np.eye(3) + np.outer(w, w) / (1 + gamma)
        x = np.r_[w @ v, m @ v, s]
        n = np.r_[gamma, w, 0]
        for u in (np.array([0.6, 0.8, 0]), np.array([0.4, 0.2, 0.3])):
            p = np.r_[1, u, 0]
            b = w + m @ u
            f = response(x, p)
            assert abs(n @ f @ n - s * (b @ b - 6 * (b @ v) ** 2)) < 3e-14
            assert (
                abs(np.trace(ETA @ f) - s * (21 * (p @ x) ** 2 - 3 * (p @ ETA @ p)))
                < 3e-14
            )
            np.testing.assert_allclose(f @ x, 0, atol=3e-14)
            np.testing.assert_allclose(divergence(x, p), 0, atol=3e-14)


def test_signed_scalar_realization():
    u = np.array([0.6, 0.8, 0])
    p = np.r_[1, u, 0]
    for x in (SOUTH, np.r_[0, 0, 0.5, 0.5, np.sqrt(0.5)]):
        lower = ETA @ x
        g = ETA - np.outer(lower, lower)
        signed = np.zeros((5, 5))
        for j in range(7):
            a = 2 * np.pi * (j + 0.25) / 7
            weight = 2 / 21 * sum(k * np.sin(k * a) for k in range(1, 4))
            ray = np.r_[1, u * np.cos(a), np.sin(a)]
            d = ray @ x
            assert abs(d) > 1e-3
            phi = abs(d) ** 1.5
            grad = 1.5 * np.sign(d) * np.sqrt(abs(d)) * (ray - d * lower)
            t = np.outer(grad, grad) - g * (grad @ ETA @ grad - 27 / 4 * phi**2) / 2
            signed += 4 / 3 * weight * np.sign(d) * t
        np.testing.assert_allclose(signed, response(x, p), atol=2e-13, rtol=0)
