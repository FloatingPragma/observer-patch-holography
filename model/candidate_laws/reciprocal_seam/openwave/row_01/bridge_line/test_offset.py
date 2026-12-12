"""Exact identities and cyclic aliases for the common-background comparison."""

from itertools import product

from sympy import Rational as Q
from sympy import expand, pi, simplify, symbols


def turns(g, c, u, v, background):
    """Negative phase angles in full turns, in fixed material order."""
    return [
        [expand(g * q * (q + 2 * (background + x)) / (2 * pi)) for q in (u, v)]
        for x in (0, c, v, u)
    ]


def test_differences():
    g, c, u, v = symbols("g c u v", real=True, nonzero=True)
    f = symbols("f", real=True)
    zero, colour, lower, upper = turns(g, c, u, v, f)
    n, k, h = [row[0] - zero[0] for row in (colour, lower, upper)]
    z = colour[1] - zero[1]
    assert (n, k, h, z) == (
        g * c * u / pi,
        g * v * u / pi,
        g * u**2 / pi,
        g * c * v / pi,
    )
    ratio = (u + v) / c
    assert simplify(z - n * (k / n) / (ratio - k / n)) == 0
    assert simplify(z - n * k / h) == 0


def test_cosine_signs_and_unbounded_alias():
    whole = turns(Q(1, 108), 1, 0, -3, 0)
    assert [2 * pi * row[1] for row in whole[:2]] == [Q(1, 12), Q(1, 36)]
    winding = symbols("winding", integer=True)
    for s, t in product((-1, 1), repeat=2):
        assert (winding + s * whole[1][1] - t * whole[0][1]).is_irrational
    alternate = turns(Q(1, 108), 1, 216 * pi, -3, -108 * pi)
    for i, j in product(range(3), range(2)):
        assert (alternate[i][j] - whole[i][j]).is_integer
    assert (alternate[3][0] - alternate[0][0]).is_irrational


def test_cyclic_alias():
    whole = turns(2 * pi / 5, 1, 0, -3, 0)
    alternate = turns(2 * pi / 5, 1, 5, -8, 0)
    for i, j in product(range(4), range(2)):
        assert (alternate[i][j] - whole[i][j]).is_integer
