"""Exact all-colour gap for the six-holder junction, up to a common phase."""

from itertools import combinations

import numpy as np
import sympy as sp

from . import junction


def polynomial():
    """Candidate factors in descending powers. Annihilation is proved separately."""
    factors = [
        [1, 0],
        [1, -1],
        [1, -8, 9],
        [3, -8, 3],
        [3, -4, -1],
        [3, 8, 3],
        [9, 8, 1],
        [19, -16, 3],
        [9, 11, -126, -114, -7, 3],
        [28, -9, -76, -6, 24, 3],
        [675, -2952, 1512, 5708, -6202, 308, 1120, -156, -33, 4],
        [
            1503,
            -660600,
            -7904736,
            -28948008,
            -33114884,
            24079848,
            72421136,
            24348024,
            -34355214,
            -23061480,
            2739008,
            4685064,
            464428,
            -270216,
            -41712,
            2472,
            135,
        ],
    ]
    return sp.prod(sp.Poly.from_list(f, sp.Symbol("t"), domain=sp.ZZ) for f in factors)


def times_i(z):
    return np.stack((-z[1], z[0]))


def test_annihilation_on_every_colour_word():
    """Check N^50 p(D/N)=0 homogeneously, so the pole N=0 is allowed."""
    perms, _, gram, actions = junction.basis(6, junction.EDGES)
    assert np.array_equal(perms[0], np.arange(6)) and gram[0, 0] == 3**6
    assert len(actions) == 5
    # Two rows of arbitrary precision integers for real and imaginary parts.
    one = np.zeros((2, 720), dtype=object)
    one[0, 0] = 1

    def step(z, plus):
        # The active gate is (I+iS)/(1+i), omitting the common electric phase.
        # C=(1+i)^5, V=C U. Apply D=i(C I+V) or N=C I-V.
        v = z
        for left, _ in actions:
            v = v + times_i(v[:, left])
        scaled = -4 * (z + times_i(z))
        return times_i(scaled + v) if plus else scaled - v

    lead, *tail = map(int, polynomial().all_coeffs())
    y = lead * one
    x = one
    for coeff in tail:
        x = step(x, False)
        y = step(y, True) + coeff * x
    residual = step(y, False)
    # The permutation representation is redundant. Its trace Gram detects
    # precisely the zero operator, including both parts of this residual.
    assert not np.any(residual @ gram)


def test_all_chords():
    """Enclose all finite Cayley roots and include the pole at U=1."""
    p = polynomial()
    intervals = p.intervals(eps=sp.Rational(1, 10**7))
    assert len(intervals) == p.degree() == 49
    bounds = []
    for (a, b), mult in intervals:
        assert mult == 1 and p.eval(a) * p.eval(b) <= 0
        # t=i(1+z)/(1-z), z=(t-i)/(t+i).
        upper = 1 + max(a * a, b * b)
        assert 4 * 4000**2 > upper  # distance squared to 1 is 4/(1+t²).
        bounds.append((a, b, upper))
    for (_, b, x), (c, _, y) in combinations(bounds, 2):
        assert c > b and 4 * 4000**2 * (c - b) ** 2 > x * y
