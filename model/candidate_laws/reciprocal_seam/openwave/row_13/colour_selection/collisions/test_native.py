"""Check factorization against an explicit electric record and active controls."""

from fractions import Fraction
from itertools import product

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.colour_selection.collisions import (
    native,
)


def test_six_independent_home_comparisons():
    r = native.run()
    v = np.eye(5) / np.sqrt(5)
    filtered = v @ np.diag([1, 1, 1, 0, 0])
    p = np.linalg.norm(filtered) ** 2
    assert abs(p**6 - float(Fraction(r["colour_given_six_singles"]))) < 1e-14
    np.testing.assert_allclose(filtered[:3, :3] / np.sqrt(p), np.eye(3) / np.sqrt(3))
    assert r["columns"] == 49 and r["touch_colour"] == 33


def test_unread_link_after_strict_and_two_swaps():
    # Fresh colours on either side of a strict service. Exchange each
    # with one weak output. Trace both weak labels, collar and three fluxes.
    first = np.array([1, 1j, -1]) / np.sqrt(3)
    second = np.array([0.6j, 0, -0.8])
    amplitudes = {}
    for i, j in product(native.COLOUR, repeat=2):
        for t in native.repair_terms(0, 6, -2):
            left = native.swap_term(i, t.left, 7)
            right = native.swap_term(t.right, j, -3)
            key = (left.left, right.right, t.collar, t.flux, left.flux, right.flux)
            amplitudes.setdefault(key, np.zeros((3, 3), complex))[
                left.right - 1, right.left - 1
            ] += complex(t.amplitude) * first[i - 1] * second[j - 1]
    assert len(amplitudes) == 4
    A = np.array(list(amplitudes.values())).reshape(4, 9)
    pair = np.kron(first, second)
    np.testing.assert_allclose(A.T @ A.conj(), np.outer(pair, pair.conj()), atol=1e-14)


def test_coherent_booking_breaks_product():
    # A randomly booked classical exchange of two orthogonal sharp
    # colours can never give the odd interference of a sign projection.
    x = np.zeros((3, 3))
    x[0, 1] = 1
    y = x.T
    assert all(np.linalg.matrix_rank(z) == 1 for z in (x, y))
    assert np.linalg.matrix_rank(x - y) == 2
    assert np.sum(((x - y) / 2) ** 2) == 0.5
