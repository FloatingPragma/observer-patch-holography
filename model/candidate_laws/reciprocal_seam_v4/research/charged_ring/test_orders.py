"""Test the signed sector by ordered labels and an independent occupied-set Hamiltonian."""

from fractions import Fraction
from itertools import combinations, permutations
from math import factorial, sqrt

import numpy as np
import pytest

from . import orders
from .release import EYE, Ring, wave
from .wiring import RIM


def test_seven_split_certificate():
    # Bound |1-2p| even on the more strongly polarized rim control.
    lo, hi = [(Fraction(j, 10**7)/4)**2 for j in (31415926, 31415927)]

    def sinc(w2, last):
        return sum((-w2)**k/factorial(2*k+1) for k in range(last+1))

    minimum = lo*sinc(hi+Fraction(1, 156**2), 7)**2
    maximum = hi*sinc(lo, 8)**2
    assert min(minimum, 1-maximum) > Fraction(999985, 2000000)
    assert orders.certificate() < Fraction(81, 1000)
    assert sqrt(orders.N)*.081**14 < 4e-14


def test_selection_and_counterfactual_without_exposure():
    s = Ring()
    v, fail, tests = orders.prepare(s)
    sign = np.array([(-1)**sum(x > y for i, x in enumerate(w) for y in w[i+1:])
                     for w in permutations(range(7))])
    success = v @ v
    assert abs(success - 1/5040) < 1e-16
    assert np.linalg.norm(v/sqrt(success)-sign/sqrt(5040)) < 4e-14
    assert abs(success+fail.sum()-1) < 2e-13
    assert abs(tests - (np.arange(1, len(fail)+1) @ fail.sum(axis=1) + len(fail)*success)) < 1e-11
    assert orders.swap_overlap(v) == pytest.approx(-1)
    idle, stopped, _ = orders.prepare(Ring(gain=0))
    assert idle @ idle == pytest.approx(1) and not np.any(stopped)
    assert orders.swap_overlap(idle) == 0


def test_translation_and_orbital_sign():
    s = Ring()
    v = orders.turns(s, 1)
    assert v["empty"] == pytest.approx([1, 1])
    assert v["pair"] == pytest.approx([-1, 1])
    assert v["one"] == pytest.approx([0, 1], abs=1e-12)
    assert v["stationary"] == pytest.approx([-1, 1])
    # Implement the translation by booked adjacent exchanges, stores fixed.
    perm = np.arange(14)
    for i in range(10, -1, -1):
        perm[i], perm[i+1] = perm[i+1], perm[i]
    np.testing.assert_array_equal(EYE[perm], orders.translate(1))
    u = orders.translate(2)
    assert np.linalg.norm(s.h @ u-u @ s.h) < 1e-14
    phase = orders.visibility(s.spectators(1)+[wave(1), EYE[12]], 12)
    assert phase == pytest.approx(1.)


def acted(s, words, psi, ignore_wrap=False):
    """Update actual occupied sets, with all crossings past other occupied roots."""
    ids = {w: i for i, w in enumerate(words)}
    out = np.zeros_like(psi)
    diagonal = s.idle.diagonal()
    for i, w in enumerate(words):
        out[i] += sum(diagonal[j] for j in w)*psi[i]
        for x, y in RIM:
            out[i] += s.gain*((x in w)+(y in w))*psi[i]
            if (x in w) == (y in w):
                continue
            j = ids[tuple(sorted(set(w) ^ {x, y}))]
            between = sum(min(x, y) < k < max(x, y) for k in w)
            sign = 1 if ignore_wrap else (-1)**between
            out[j] -= sign*s.gain*psi[i]
    return out


def test_stationary_charges_and_a_wrong_seam_sign():
    words = list(combinations(range(14), 7))
    s = Ring()
    common = s.spectators(1)
    for pair in ([wave(0), EYE[12]], [wave(0), wave(1)], [EYE[12], EYE[13]]):
        columns = common+pair
        psi = np.linalg.det(np.column_stack(columns)[words])
        assert np.linalg.norm(psi) == pytest.approx(1)
        target = sum(s.work(columns))*psi
        assert np.linalg.norm(acted(s, words, psi)-target) < 5e-12
        if np.array_equal(pair[1], EYE[12]):
            # Only the six-rim-load word crosses an odd number of others.
            assert np.linalg.norm(acted(s, words, psi, ignore_wrap=True)-target) > .5
