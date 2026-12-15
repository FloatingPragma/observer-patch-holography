"""Ordered source contrasts and a common-apex area control on the same guide."""

from fractions import Fraction as R

import numpy as np

from . import exterior_balance as e
from . import test_individual_ends as ends
from . import test_triangle_area as port


def odd(i, j):
    ordered = np.arange(81).reshape((3,) * 4)
    return (np.eye(81) - np.eye(81)[ordered.swapaxes(i - 1, j - 1).ravel()]) / 2


def test_two_pair_mixtures():
    # Clear the normalizer 81. The remaining matrix arithmetic is dyadic.
    eye = np.eye(81)
    p, r, mid = odd(1, 2), odd(1, 3), odd(2, 3)
    assert np.trace(p) == np.trace(r) == 27 and np.trace(p @ r) == 9
    plus = p + (eye - r)
    minus = r + (eye - p)
    assert np.array_equal(plus + minus, 2 * eye)
    d = plus - minus
    assert np.array_equal(e.MID @ d @ e.MID.conj().T, -2 * ends.D)
    assert np.array_equal(ends.D, 2j * (mid @ p - p @ mid))
    # The four-visit end decoder sees exactly these two ordered changes.
    delta = e.A.conj().T @ d @ e.A
    assert np.array_equal(np.einsum("ab,kba->k", delta, ends.SCORES), [36, -36])
    for labels in [plus, minus]:
        rho = e.A.conj().T @ labels @ e.A
        pooled = ends.U @ rho @ ends.U.conj().T
        assert np.array_equal(pooled.diagonal(), np.ones(81))


def test_entropy_rates_and_common_detector():
    assert e.ref.certificate()[-1] > 0.034 > 2 / 64
    rho = e.A.conj().T @ e.reference() @ e.A
    tangent = 2 * e.A.conj().T @ (odd(1, 2) - odd(1, 3)) @ e.A / 81
    basis = e.labels("A")
    levels = np.repeat(e.VALUES, e.RANKS)

    def readings(matrix):
        return np.array(
            [(basis.conj().T @ x @ basis).diagonal().real for x in e.triples(matrix)]
        )

    reference = readings(rho)
    change = readings(tangent)
    assert np.min(reference - abs(change) / 64) > 0
    expected = np.array([4 / 9, -4 / 9])
    np.testing.assert_allclose(change @ levels, expected, rtol=0, atol=2e-13)
    slopes = -np.sum(change * (1 + np.log(reference)), axis=1)
    np.testing.assert_allclose(slopes, e.BETA * expected, rtol=0, atol=2e-13)
    # The three conditional match choices are blind individually.
    measured = e.A @ tangent @ e.A.conj().T
    for effect in e.detector():
        assert abs(np.vdot(effect, measured)) < 1e-13
    assert 2 * 158 * R(4, 100000) < R(1, 72)


def test_common_apex_and_local_change():
    links = port.guide_pairs()
    assert links[1:4] == [(1, 2), (0, 3), (2, 1)]
    # Any common reciprocal ruler, including anisotropic recalibrations.
    for a, b in [
        (np.array([1, 2, 0]), np.array([1, 0, 0])),
        (np.array([3, -5, 1]), np.array([-1, 2, 4])),
    ]:
        left = np.cross(a, b)
        right = np.cross(b, b - a)
        assert np.array_equal(left, right)
        assert left @ (b - a) == 0
        for apex in np.eye(3, dtype=int):
            assert left @ (apex + a) == right @ apex
    # A local shear breaks area equality even at exactly fixed volume.
    # Use a and c in units 1/sqrt(5), b in units one.
    a = np.array([1, 2, 0])
    b = np.array([1, 0, 0])
    c = np.array([0, 2, 2])
    for j in (-1, 0, 1):
        t = R(j, 16)
        u, v = 16 * a + j * c, 16 * a - j * c
        for w, s in [(u, t), (v, -t)]:
            normal = np.cross(w, b)
            assert R(int(normal @ c), 6 * 16 * 5) == R(-2, 15)
            assert R(int(normal @ normal), 4 * 16**2 * 5) == ((1 + s) ** 2 + s**2) / 5
        assert R(int(u @ u - v @ v), 16**2 * 5) == 16 * t / 5
