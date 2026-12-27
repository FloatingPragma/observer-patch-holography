"""An interval certificate for increasing preparation lengths. No new sphere run."""

from fractions import Fraction

import pytest
import sympy as sp

from ...janus_carry.trial import neighbours
from . import envelope, reader


@pytest.mark.parametrize("cut", [2, 4])
def test_upper_interval(cut):
    z = sp.Symbol("z")
    for n in (1, 2, 4, 7):
        a, epsilon = envelope.envelope(n, Fraction(1, cut))
        assert all(c.q & (c.q-1) == 0 for c in a)
        p = sum(c*z**i for i, c in enumerate(a))
        # Verify the finished rational polynomial independently of the tail estimate.
        square = sp.Poly(4*(1-z)*p**4, z)
        upper = 1-sp.Rational(1, cut**2)
        assert 1 < square.eval(0) < (1+epsilon)**2
        for threshold in (1, (1+epsilon)**2):
            assert (square-threshold).count_roots(0, upper) == 0
        # The lower bound for all nonnegative powers of degree at most 2n-2.
        assert (2*epsilon+epsilon**2)*sp.chebyshevt(4*n-3, 2/upper-1) >= 1
        if n == 7 and cut == 2:
            assert epsilon < sp.Rational(4, 1000)
    with pytest.raises(ValueError):
        envelope.envelope(0, Fraction(1, cut))


@pytest.mark.parametrize("level", [0, 1])
def test_local_directions(level):
    _, rows, _ = reader.surface(neighbours(level))
    a, _ = envelope.envelope(7, Fraction(1, 2))
    raw = {(i, j): 1 if (i+j*7)%11 < 6 else -1 for i, row in enumerate(rows) for j in row}
    result = envelope.apply(a, raw)

    def column(v, reverse):
        return [sp.Rational(1, len(row))*sum(v[j, i] if reverse else v[i, j] for j in row)
                for i, row in enumerate(rows)]

    def average(values):
        return [sum(values[j] for j in row)/len(row) for row in rows]

    for reverse in (True, False):
        current = column(raw, reverse)
        total = [0]*len(rows)
        for coeff in a:
            total = [x+coeff*y for x, y in zip(total, current, strict=True)]
            current = average(average(current))
        assert total == column(result, reverse)
