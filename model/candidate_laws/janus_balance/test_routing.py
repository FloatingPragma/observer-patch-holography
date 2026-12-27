"""Bound the two missing principal biases with rational Taylor intervals."""

from fractions import Fraction
from math import isqrt

import pytest

from . import joint, menu, rate, routing
from .exact import Q, ROOT
from .test_rate import A, C, D, S, cosine_bound, exp_bound


def test_sign_counts():
    # Build the support a second way, projecting the individual axes first.
    def sums(n):
        terms = {ROOT*menu.dot(i, 0) for i in menu.network.ports}
        out = {Q()}
        for _ in range(n):
            out = {x+y for x in out for y in terms}
        return out

    singles = {(1-joint.DOUBLE)*x/6 for x in sums(6)}
    pairs = {joint.DOUBLE*x/15 for x in sums(15)}
    assert routing.possible() == {a+b for a in singles for b in pairs}
    assert len(routing.possible()) == 3339
    assert sum(map(len, routing.shifts().values())) == 6321


def target(word, prefix):
    unit = Fraction(1, 10**19)

    def angle(w, digits):
        x = digits*unit
        assert 0 < x < x+unit < 3
        assert cosine_bound(x, 20)[0] > rate.geometry(w)[0] > cosine_bound(x+unit, 20)[1]
        return x

    def bias2(q):
        return ((q-1)/(q+1))**2

    a = angle(A, 22142974355881810060)
    b = angle(word, 14123634787908531523 if word == C else 21624939881699676507)
    gap = 25170055123279296255*unit
    assert bias2(exp_bound(gap, 42)[1]) < S < bias2(exp_bound(gap+unit, 42)[0])
    low = exp_bound(b*gap/(a+unit), 42)[0]
    high = exp_bound((b+unit)*(gap+unit)/a, 42)[1]
    scale = 5*rate.geometry(word)[1][0][0]
    lo = Fraction(prefix, 10**15)
    hi = lo+Fraction(1, 10**15)
    assert 0 < lo**2 < scale*bias2(low) < scale*bias2(high) < hi**2
    return lo, hi


@pytest.mark.parametrize("word, prefix, count, previous, following", [
    (C, 1025614152287888, 74, Q(1), (13-3*ROOT)/6),
    (D, 954406419524593, 73, ROOT-Q(4)/3, Q(1)),
])
def test_exclusion(word, prefix, count, previous, following):
    lo, hi = target(word, prefix)
    rows = list(routing.attainable(word))
    assert len(rows) == count
    z = [v for v, _, _ in rows]
    i = z.index(previous)
    assert previous < lo < hi < following == z[i+1]
    gap = ROOT/100 if word == C else ROOT/50
    assert lo-previous > gap and following-hi > gap
    # Compare every returned route with actual changed sharp questions.
    for value, x, y in rows:
        wanted = routing.projection(x, y)
        for counts, n in ((x, 6), (y, 15)):
            excess = n-sum(map(abs, counts))
            assert excess >= 0 and not excess % 2
        for word_used in ((), word):
            for j in menu.AXES:
                first, second = [
                    sum(t*rate.six.contrast(u, j, word_used)
                        for u, t in zip(menu.AXES, counts, strict=True))
                    for counts in (x, y)
                ]
                answer = (1-joint.DOUBLE)*first/6+joint.DOUBLE*second/15
                assert answer == wanted[menu.AXES.index(j)]
                if j == 0:
                    assert ROOT*answer == value

    # Even access to all the logical opening choices leaves a finite grid.
    # This independent test allows every integer constant term.
    unit = 10**15
    root = isqrt(5*unit**2)
    assert 2*unit < root < root+1 < 3*unit
    denominator = 8640
    bound = 51840
    for b in range(-bound, bound+1):
        rem = (denominator*prefix-b*root) % unit
        margin = min(rem, unit-rem)-abs(b)-denominator
        assert margin*10**11 > denominator*(root+1)
