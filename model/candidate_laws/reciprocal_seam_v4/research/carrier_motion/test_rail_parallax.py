"""Exact timing controls, gain ambiguities and the two-tag counterexample."""

import pytest
import sympy as sy

from . import rail_parallax as par
from .rail_motion import read


def test_examples():
    assert par.make() == read("rail_parallax")
    lo, hi = par.bounds(3, sy.Rational(36, 11), sy.Rational(1, 1000))
    assert sy.Rational(246, 1000) < lo < sy.Rational(1, 4) < hi < sy.Rational(254, 1000)


def test_signed_moments():
    h = sy.Rational(1, 25)
    gains = (3, -7, 5)
    for offset in [-101, 0, 67]:
        for rate in [sy.Rational(1, 11), 1, 17]:
            profile = par.generate(2, h, gains)
            M = par.observe(profile, rate, offset)
            assert (
                par.three_orders(M)
                == par.two_orders(M[[0, 2], :])
                == (sy.Rational(2, rate), 4 * h)
            )
    # Shifting the quadrupole timing only can give the flat answer.
    M = par.observe(profile, 1, 0)
    shift = M[1, 1] / M[1, 0] - M[2, 1] / M[2, 0]
    M[2, 2] += 2 * shift * M[2, 1] + shift**2 * M[2, 0]
    M[2, 1] += shift * M[2, 0]
    assert par.three_orders(M) == (2, 0)
    assert par.two_orders(M[[0, 2], :]) != (2, 0)
    M[1, 0] = 0
    with pytest.raises(ValueError):
        par.three_orders(M)


def test_two_identical_tag_rows_different_radii():
    # Two tags give the same two arrays with ratio 1/2 or 1/3.
    for c in [sy.Integer(2), sy.Integer(3)]:
        a = 1 / (c - 1)
        D = 3 / (1 + a * c)
        b2 = D * a / (3 * (c - 1))
        b1 = b2 / (4 - D * a * c)
        # Choose values of the jet of a single profile on each tag.
        v = []
        for p, q in ((0, 1), (1, 0)):
            u = 1 - p / a
            v.append([1, u, q / b1 + 3 * u - 3])

        def response(C, b, v=v, a=a):
            return sy.Matrix([par.incoming(t, C, 0) for t in v]) * sy.diag(-1, -a, -b)

        assert response(1, b1) == sy.Matrix([[1, 0, 1], [1, 1, 0]])
        assert response(c, b2) == sy.Matrix([[1, 1, 4], [1, 2, 3]])


def test_no_monopole_division():
    # Zero monopole value on two tags, arbitrary nonsingular shared mixing of the rows.
    A = sy.Matrix([[1, 0, 0], [-2, 1, 3], [0, 0, 1]])

    def trial(c, g):
        return (
            A
            * sy.Matrix([par.incoming(row, c, 1) for row in sy.eye(3).tolist()])
            * sy.diag(*g)
        )

    a, b = trial(3, [2, 5, -1]), trial(2, [4, -1, 17])
    assert par.compare(a, b)[0] == sy.Rational(3, 2)
    with pytest.raises(ValueError):
        par.compare(a, a)
