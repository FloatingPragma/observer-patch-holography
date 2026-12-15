"""Independent quadratures and matrix checks on the Maxwell plateau."""

import json
from math import cosh, exp, log, pi

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from . import strip_limit as s


def test_nested_and_order_of_limits():
    data = json.loads(s.OUT.read_text())
    assert data == json.loads(json.dumps(s.report()))
    old = np.array([1.0])
    z, j = 0, 0
    for level in range(1, 9):
        grid = s.partitions(level)
        assert np.isin(old, grid).all()
        assert grid[0] == 2.0**-level and grid[-1] == level
        assert np.max(np.diff(grid) / grid[:-1]) <= 2.0**-level
        old = grid
        coeff, coupling = s.coefficients(level)
        assert z < coeff < s.K and coupling > j
        np.testing.assert_allclose(
            s.coefficients(level, 24), [coeff, coupling], rtol=1e-12
        )
        band = quad(lambda x: 2 * pi * x * s.h2(x), grid[0], grid[-1])[0]
        assert band / (1 + 2.0**-level) <= coeff <= band
        z, j = coeff, coupling
    assert abs(s.error(z, j, 1e-20) - (s.K - z)) < 2e-12
    assert s.error(z, j, 1e-12) < 0.017
    assert s.error(z, j, 1e-9) > s.error(*s.coefficients(6), 1e-9)


def test_operator_overlap_before_counting():
    # Evaluate every one-axis overlap directly on truncated Fock matrices.
    dim = 38
    a = np.diag(np.sqrt(np.arange(1, dim)), 1)
    q = 0.32
    p = q ** np.arange(dim)
    p /= p.sum()
    amplitude = 0.28

    def shift(x):
        u = expm(x * (a.T - a))
        return (u * p) @ u.T

    overlaps = []
    for x in [-amplitude, 0, amplitude]:
        for y in [-amplitude, 0, amplitude]:
            actual = (shift(x) * shift(y) / p).sum()
            assert abs(actual - exp((1 / q - q) * x * y)) < 1e-12
            overlaps.append(actual)
    signed = (shift(amplitude) + shift(-amplitude)) / 2
    assert abs((signed**2 / p).sum() - cosh((1 / q - q) * amplitude**2)) < 1e-12
    # Selecting a specific axis alone has a linear coherent relative entropy.
    d = np.diag(shift(amplitude))
    assert abs((p - d) @ np.log(p) + log(q) * amplitude**2) < 1e-12
    # Keeping only diagonal number records loses the entire sign comparison.
    np.testing.assert_allclose(d, np.diag(shift(-amplitude)), atol=1e-14)
    assert np.linalg.norm(shift(amplitude) - shift(-amplitude)) > 0.3


def test_six_shift_mixture_and_entropy_bound():
    # Explicit three-axis vacuum product. The unshifted magnetic factors cancel.
    n = 6
    q = 0.08
    p = q ** np.arange(n)
    p /= p.sum()
    weights = np.kron(p, np.kron(p, p))
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    for amplitude in [0.03, 0.003]:
        u = expm(amplitude * (a.T - a))
        plus = (u * p) @ u.T
        minus = (u.T * p) @ u
        shifted = (plus + minus) / 2
        blank = np.diag(p)
        mixed = (
            sum(
                np.kron(x, np.kron(y, z))
                for x, y, z in [
                    (shifted, blank, blank),
                    (blank, shifted, blank),
                    (blank, blank, shifted),
                ]
            )
            / 3
        )
        eig = np.linalg.eigvalsh(mixed)
        rel = eig @ np.log(eig) - mixed.diagonal() @ np.log(weights)
        petz = (mixed**2 / weights).sum()
        assert 0 < rel < log(petz)
        assert abs(petz - 1 - (cosh((1 / q - q) * amplitude**2) - 1) / 3) < 1e-8
        chi = -eig @ np.log(eig) + weights @ np.log(weights)
        assert abs((chi + rel) / amplitude**2 + log(q)) < 1e-4


def test_logarithmic_taper():
    # Scale R=1. Integrate the whole weighted angular energy in log radius.
    # Quintic smoothstep has int (g')^2 = 10/7. Smooth approximants have
    # the same limit by density in the first derivative norm.
    def collar(L, linear=False):
        hi = 1 / L
        lo = hi * exp(-L)

        def integrand(y):
            z = lo + (hi - lo) * y if linear else hi * exp(L * (y - 1))
            dz = (hi - lo) if linear else L * z
            r = 1 - z
            g = 10 * y**3 - 15 * y**4 + 6 * y**5
            rg = -r * 30 * y**2 * (1 - y) ** 2 / dz
            intensity = g * g + 2 * g * rg / 3 + rg * rg / 6
            return 4 * pi**2 * r * r * z * (1 - z / 2) * intensity * dz

        return quad(integrand, 0, 1, epsabs=1e-11)[0]

    for L in [8, 32, 128]:
        assert collar(L) < 4 * pi**2 * (1 / (2 * L**2) + 10 / (42 * L))
    assert collar(128) < 0.075 and collar(128, True) > 1
