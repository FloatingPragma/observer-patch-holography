"""Ordered guide records and conditional finite-Gram clock tests."""

import numpy as np
import sympy as sp

from ..row_28 import guide_current as guide

RETURNS = (1, -sp.Rational(1, 4) - sp.I / 2, -sp.Rational(1, 8), -sp.Rational(1, 32))


def gram(n):
    return sp.Matrix(
        n, n, lambda i, j: RETURNS[i - j] if i >= j else sp.conjugate(RETURNS[j - i])
    )


def test_four_consecutive_returns():
    measured = guide.ordered(guide.tapes(3))
    np.testing.assert_allclose(measured, np.array(RETURNS, complex), atol=1e-13, rtol=0)
    assert [gram(n).det() for n in range(1, 5)] == [
        1,
        sp.Rational(11, 16),
        sp.Rational(13, 32),
        sp.Rational(3589, 16384),
    ]
    assert sp.im(gram(4)).det() == sp.Rational(1, 16)


def test_low_rank_tangents_and_finite_changes():
    # Sample profile values, not an inferred preparation on the colour taps.
    compact = sp.Matrix([1, -1])
    beam = sp.Matrix(4, 4, lambda i, j: -sp.Rational((i - j) ** 2, 2))
    for change, rank in [(compact * compact.T, 1), (beam, 3)]:
        n = change.rows
        c = gram(n)
        d = c.inv() * c.T
        h = change / 128
        assert all((c + h)[:i, :i].det() > 0 for i in range(1, n + 1))
        rhs = h * (sp.eye(n) - d)
        assert rhs.rank() == rank < (sp.eye(n) - d).rank() == n
        assert ((c + h).T - (c + h) * d - rhs).expand().is_zero_matrix


def test_full_rank_change_doubles_the_rate_with_fixed_commutator():
    c = gram(4)
    new = (c * sp.re(c).inv() * c / 2).expand()
    assert sp.im(new) == sp.im(c)
    assert (new - c).rank() == 4
    assert (new.inv() * new.T - (c.inv() * c.T) ** 2).expand().is_zero_matrix
