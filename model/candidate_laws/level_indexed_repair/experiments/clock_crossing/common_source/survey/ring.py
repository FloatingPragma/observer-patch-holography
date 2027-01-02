"""Read the ten-station comparison directly and check the precision bound."""

from fractions import Fraction
from itertools import product
from math import cos, dist, isclose, pi, sin, sqrt
from pathlib import Path
from runpy import run_path


PAIR = run_path(str(Path(__file__).with_name("readers.py")))
ORDER = (2, 7, 20, 23, 12, 3, 6, 21, 22, 13)
PAIRS = tuple(product(ORDER[::2], ORDER[1::2]))


def separation(i, j):
    return min((i-j) % 10, (j-i) % 10)


def read(words, readers):
    """No map or pulse times enter this comparison."""
    measured = PAIR["pairs"](words, readers, 0, dict.fromkeys(ORDER, 3))
    assert len(measured) == 150
    for i, u in enumerate(ORDER):
        for step in (1, 3, 5, 7, 9):
            v = ORDER[(i+step) % 10]
            d = min(step, 10-step)
            for k in (1, 2, 3):
                assert measured[u, v, k][2:] == (3*d, d)
    for mark in (1, 2, 3):
        credit_check(measured, mark)
    return measured


def credit_check(measured, mark):
    """Allow independent rounding at launch and return. No reconstructed timestamps."""
    def gap(i, step):
        u, v = ORDER[i % 10], ORDER[(i+step) % 10]
        return measured[u, v, mark][1]-3*mark

    for i in range(10):
        assert gap(i, 5) == 13
        near = set()
        for step in (1, -1):
            q = gap(i, step)
            near.add(q)
            assert gap(i, 3*step) == q+6
            assert gap(i+5, step) == q and gap(i+5, 3*step) == q+6
        assert len(near) == 2 and near <= {1, 2, 3}
        # Worst row in the squared-distance bound, including one credit
        # of possible interval error and a further 1% in each bin width.
        upper = 2*sum((gap(i, step)+1)**2 for step in (1, -1, 3, -3))
        assert upper <= 412
        assert 101**2*upper < 99**2*3*(gap(i, 5)-1)**2


def margin(a, b, h):
    """Positive rules out the stated flat model. See RING.md."""
    assert 0 < a <= b < h
    return 3*h*h-4*(a*a+b*b)


def within_band(u, v, group):
    """Integer comparison of antipodal chord lengths at error 561/1000."""
    dot = sum(x*y for x, y in zip(u, v, strict=True))
    product_norms = sum(x*x for x in u)*sum(y*y for y in v)

    def above(length):
        # 4439^2 (1 + dot / sqrt(product_norms)) >= 2 length^2
        left = 4439**2*dot
        right = 2*length**2-4439**2
        if left < 0 <= right:
            return False
        if right < 0 <= left:
            return True
        if left >= 0:
            return left**2 >= right**2*product_norms
        return left**2 <= right**2*product_norms

    return above(1000*group-561) and not above(1000*group+561)


def controls():
    # Opposite pairs on the selected circle. Independent of lane assignment.
    for offset in (0, 1):
        for i in range(offset, 10, 2):
            assert separation(i, i+5) == 5
            assert sorted(separation(i, j+5) for j in range(offset, 10, 2)
                          if j != i) == [1, 1, 3, 3]
            for j in range(offset, 10, 2):
                assert separation(i, j+5) == separation(j, i+5)
    assert margin(1, 3, 4) == 8
    assert margin(3, 7, 9) == 11  # twice the nearest-rounding limits

    def residual(e):
        return margin(1+e, 3+e, 5-e)

    lo, hi = Fraction(54, 100), Fraction(55, 100)
    assert residual(lo) > 0 > residual(hi)
    # A mixture of two regular pentagons attains the limiting error.
    # Check the mixing interval with rational bounds as well.
    assert Fraction(1, 10) < ((1+lo)/(5-lo))**2 < ((1+hi)/(5-hi))**2 < Fraction(1, 8)
    e = (sqrt(1136)-31)/5
    h = 5-e
    small, large = (3-sqrt(5))/8, (3+sqrt(5))/8
    w = (((1+e)/h)**2-small)/(large-small)
    assert lo < e < hi and 0 < w < 1

    def point(i):
        # The two angular rates are chosen so opposite stations are antipodes.
        t = i*pi/5
        a, b = h*sqrt(1-w)/2, h*sqrt(w)/2
        return (a*cos(t), a*sin(t), b*cos(3*t), b*sin(3*t))

    for i, j in product(range(0, 10, 2), range(1, 10, 2)):
        gap = separation(i, j)
        error = dist(point(i), point(j))-gap
        assert isclose(error, -e if gap == 5 else e, abs_tol=1e-12)
    # A three-dimensional Gram matrix must have a null vector of sum zero.
    a = 2*Fraction(1556, 4444)**2-1
    b = 2*Fraction(3556, 4444)**2-1
    delta = 1+2*(a+b)
    assert a < b and Fraction(2237, 1000)**2 > 5
    assert 2-a-b+Fraction(2237, 1000)*(a-b) > 3*delta > 0
    for step in (1, 3):
        # The pairs with this separation form one cycle on the five opposites.
        cycle = [(k*(5-step)) % 10 for k in range(5)]
        assert len(set(cycle)) == 5
        assert all(separation(cycle[i], cycle[i-1]+5) == step for i in range(5))
    vectors = ((0, 0, 1000), (-556, 0, -831), (925, -248, 287),
               (-945, 158, 287), (610, 248, -753))
    for i, j in product(range(5), repeat=2):
        assert within_band(vectors[i], vectors[j], separation(4*i, 4*j+5))
    # A half-open bin starting at the reported integer admits a 4D fit.
    short = Fraction(199, 100)
    assert 1 < short < 2 and 9 < Fraction(75, 4)-short**2 < 16
    assert Fraction(1, 8) < (short/5)**2 < Fraction(1, 4)
    return e
