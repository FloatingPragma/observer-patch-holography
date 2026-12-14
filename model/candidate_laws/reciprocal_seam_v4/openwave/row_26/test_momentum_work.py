"""Pressure per branch, the interval comparison and a conditional dispersion."""

import json

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import momentum_work as m
from .history_check import compare

DATA = json.loads(m.OUT.read_bytes())


def test_raw_modes():
    compare(m.read(), DATA)
    for k, v, case in zip(DATA["pitch"], DATA["current"], DATA["modes"], strict=True):
        q = 3 + np.cos(k)
        for s, row in zip((-1, 1), case, strict=True):
            score = q + s * np.sqrt(4 - (q - 2) ** 2)
            assert abs(row["Q"] - score) < 1e-12
            assert abs(row["S"] - score * v * v) < 1e-10
            assert abs(row["S"] / v - q * v - s * np.sin(k)) < 1e-10


def test_exact_pressure_on_both_eigenlines():
    # N times the plane projector has entries cos(q d) where d is
    # ring distance, times two. Check traces against I,Q separately.
    for n, c in [(6, -1), (4, 0), (6, 1)]:
        x = [2, c]
        for _ in range(n - 2):
            x.append(c * x[-1] - x[-2])
        r = m.standing.ring(n)
        plane = np.array(x)[(r[:, None] - r[None, :]) % n]
        eye = np.eye(n)
        diff = np.diff(eye, axis=0)
        p = diff[:, :, None] * diff[:, None, :] / 2
        a, b = (eye - (1 + 1j) * p[j::2].sum(0) for j in (1, 0))
        f = b @ a
        score = 2 * eye - (1 - 1j) * f - (1 + 1j) * f.conj().T
        direct = 2 * (p[0] + p[-1]).astype(complex)
        for i in range(1, n - 1):
            j = i - (i - 1) % 2
            t = eye - (1 + 1j) * p[j]
            direct += p[j] + 2 * t.conj().T @ p[2 * i - 1 - j] @ t
        np.testing.assert_array_equal(score, direct)
        np.testing.assert_array_equal(plane @ score, score @ plane)
        err = (6 - c) * n * p[0] - (2 - c) * score
        for h in [eye, score]:
            assert np.trace(plane @ h @ err) == 0
        assert 2 * n * np.trace(plane @ score @ score) > np.trace(plane @ score) ** 2


def test_group_integrals_and_error_margins():
    # Independent quadrature of dQ/v. S is only read on the endpoints.
    u, w = leggauss(32)
    for name, s in (("pair", 0), ("low", -1), ("high", 1)):
        data = DATA["tests"][name]
        x = np.array(data["work_over_speed"])
        y = np.array(data["integrated_group"])
        k = np.array(DATA["pitch"])
        points = k[:-1, None] + np.diff(k)[:, None] * (1 + u) / 2
        dw = (1 + np.cos(points)) / 2
        integrand = -2 * np.sqrt(1 - dw * dw) + 2 * s * dw
        np.testing.assert_allclose(
            np.diff(y), np.diff(k) * (integrand @ w) / 2, atol=1e-10, rtol=0
        )
        ratios = np.diff(y) / np.diff(x)
        assert abs(ratios[0] - ratios[1]) > 0.13
        assert min(abs(np.diff(x))) > 0.425 and max(abs(x)) < 3.16
        assert max(abs(ratios)) < 2.84
        assert data["middle_residual"] > 0.038
    # Uniform bounds, exact pitches and specified smooth continuation.
    e = 0.00021
    assert (24e-5 + 3.16 * e) / (0.447 - e) < 0.0021
    assert 4 * e / (1 - 0.655**2) ** 2 < 0.0026
    assert 2 * (0.0026 + 2.84 * 0.0021) / (0.425 - 2 * 0.0021) < 0.041


def test_conditional_energy():
    # With measured S continued to all pitches the canonical work law
    # forces p=s q_s v in normalized units. Check E' = s v p'.
    band = np.linspace(np.pi / 3, 2 * np.pi / 3, 31)
    for s in (-1, 1):

        def momentum(k):
            x = 1 + np.cos(k)
            return s * np.sqrt(x * (2 + x)) + np.sin(k)

        v = np.sqrt((1 + np.cos(band)) / (3 + np.cos(band)))
        k = band + 1e-18j
        dp = momentum(k).imag / 1e-18
        de = m.conditional_energy(k, s).imag / 1e-18
        assert min(abs(dp)) > 0.35
        np.testing.assert_allclose(de, s * v * dp, atol=1e-14, rtol=0)
        theta = np.pi / 2 + s * np.arccos((1 + np.cos(band)) / 2)
        q = 2 - 2 * np.cos(theta) + 2 * np.sin(theta)
        candidate = q - theta - np.log1p(np.sin(theta))
        np.testing.assert_allclose(
            m.conditional_energy(band, s), candidate, atol=1e-14, rtol=0
        )
