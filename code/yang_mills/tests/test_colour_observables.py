"""Check what the invariant Maxwell comparisons can distinguish in Section 16."""

import sys
from itertools import permutations
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from colour_probe import dagger, generators

BASIS = np.asarray(list(generators()))


def cubic_tensor():
    raw = np.einsum("aij,bjk,cki->abc", BASIS, BASIS, BASIS)
    total = sum(raw.transpose(order) for order in permutations(range(3)))
    np.testing.assert_allclose(total.imag, 0, atol=1e-14)
    return total.real / 6


def gaussian_pair(d, covariance):
    # Sum all 15 Gaussian contractions on two unit-covariance apertures.
    trace = np.einsum("aab->b", d)
    one = 9 * trace @ covariance @ trace
    three = 6 * np.einsum("abc,ad,be,cf,def", d, covariance, covariance, covariance, d)
    return one + three


def adjoint(u):
    return 2 * np.einsum("aij,bji->ab", BASIS, u @ BASIS @ dagger(u)).real


def test_cubic_against_larger_averaging_group():
    d = cubic_tensor()
    np.testing.assert_allclose(np.einsum("aab->b", d), 0, atol=1e-14)
    var = gaussian_pair(d, np.eye(8))
    assert var == pytest.approx(5)
    u = expm(1j * (1.7 * BASIS[4] + BASIS[0] - 0.29 * BASIS[6]))
    rho = (1 / 2) ** 4
    for r in [np.eye(8), adjoint(u)]:
        pair = gaussian_pair(d, rho * r) / var
        assert pair == pytest.approx(1 / 4096, abs=1e-15)
        assert np.linalg.det(-r) == pytest.approx(1)
        # Pair the SO(8) integrand at R and -R on just one aperture.
        assert pair + gaussian_pair(d, -rho * r) / var == pytest.approx(0)
        # The normalized square alone cannot resolve these choices.
        assert np.sum((-rho * r) ** 2) / 8 == pytest.approx(1 / 256)


def test_centre_control():
    z = np.exp(2j * np.pi / 3)
    u = expm(1j * (BASIS[4] - BASIS[1]))
    np.testing.assert_allclose(adjoint(z * u), adjoint(u), atol=1e-14)
    # The same change on one link of a fundamental identity square is visible.
    assert np.trace(z * np.eye(3)).real / 3 == pytest.approx(-0.5)
