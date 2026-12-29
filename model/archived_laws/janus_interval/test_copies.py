"""Exact lower bounds and blind Janus realizations of the two endpoint tables."""

from itertools import combinations_with_replacement
from math import comb, prod

import sympy as sp

from ..janus import law as native, network
from .reader import angle

R = sp.Rational
ROOT = sp.sqrt(5)
PORTS = network.ports


def native_chances():
    """Fresh positive verdict, summing over the actual poles at fixed request."""
    peer = network.levels()[0][0].across.tolist()[0][0]
    table = sp.zeros(12)
    for p in PORTS:
        for q in PORTS:
            for u in PORTS:
                if native.service(0, 0, peer, p, q, u).w > 0:
                    a, b = native.weight(q, u)
                    table[p, q] += (a + ROOT*b)/40
    return table.expand()


def kernel(x, y):
    dot = dict(same=1, opposite=-1, acute=1/ROOT, obtuse=-1/ROOT)
    return sp.Matrix([[
        (1-y)/12 + (x-y)*dot[angle(p, q)]/4 + y*int(p == q)
        for q in PORTS
    ] for p in PORTS]).expand()


def bernstein_inverse():
    bernstein = sp.Matrix([[comb(3, k)*a**k*(1-a)**(3-k) for k in range(4)]
                           for a in (0, (1-1/ROOT)/2, (1+1/ROOT)/2, 1)])
    return bernstein.inv()


def test_classical_branches():
    # Adaptive choices select a nonnegative mixture of branches. Once a branch
    # is fixed, each verdict is equivalent to one signed request.
    chances = native_chances()
    groups = [[p for p in PORTS if angle(p, 0) == name]
              for name in ("opposite", "obtuse", "acute", "same")]
    average = sp.Matrix([[R(int(p in group), len(group)) for p in PORTS] for group in groups])
    weights = (bernstein_inverse()*average).applyfunc(sp.simplify)
    for count in (2, 3):
        which = sp.Matrix([[-1, 3, -3, 1]])*weights if count == 2 else weights[2, :]
        for signed in combinations_with_replacement(PORTS, count):
            value = sp.expand(sum(which[p]*prod(chances[p, q] for q in signed) for p in PORTS))
            if count == 2:
                assert value == 0
            else:
                assert value >= 0


def test_impossible_with_fewer_inputs():
    # Four distinct latitudes determine the cubic.
    short = kernel(R(1, 4), R(1, 8))
    long = kernel(R(1, 16), R(1, 64))
    rows = [next(p for p in PORTS if angle(p, 0) == name)
            for name in ("opposite", "obtuse", "acute", "same")]

    def coefficients(table):
        return (bernstein_inverse()*sp.Matrix([table[p, 0] for p in rows])).applyfunc(sp.simplify)

    assert coefficients(short) == sp.Matrix([2, 5, -2, 11])/48
    b = coefficients(long)
    assert b == sp.Matrix([27, 32, 27, 42])/384
    assert b[3]-3*b[2]+3*b[1]-b[0] != 0
    for table, y in ((short, R(1, 8)), (long, R(1, 64))):
        def pair(p):
            return (table[p, :] + table[network.opp[p], :])/2

        assert sum(abs(a-b) for a, b in zip(pair(0), pair(rows[2]), strict=True))/2 == y


def lottery(n, yes):
    """Output mass on the majority pole, its opposite and the two rings."""
    count = min(yes, n-yes)
    if not count:
        reverse = ((49+ROOT)/128 if n == 3 else -R(1, 16)+77*ROOT/1200)
        return 1-reverse, reverse, 0, 0
    if count == 2:
        return 0, 0, R(1, 2), R(1, 2)
    if n == 3:
        same, acute = (38+ROOT)/96, R(25, 192)
    else:
        same, acute = -R(17, 192)+77*ROOT/1600, R(77, 96)
    return same, 1-same-acute, acute, 0


def test_blind_native_measurement():
    chances = native_chances()
    names = ("same", "opposite", "acute", "obtuse")
    for n, x, y in ((3, R(1, 16), R(1, 64)), (4, R(1, 4), R(1, 8))):
        result = sp.zeros(12)
        for yes in range(n+1):
            weights = lottery(n, yes)
            assert all(w >= 0 for w in weights) and sum(weights) == 1
            by_class = dict(zip(names, weights, strict=True))
            # The input is used only by the independent native comparisons.
            outcomes = chances.applyfunc(
                lambda a: sp.expand(comb(n, yes)*a**yes*(1-a)**(n-yes))
            )
            decision = sp.zeros(12)
            for q in PORTS:
                majority = q if 2*yes >= n else network.opp[q]
                for r in PORTS:
                    name = angle(majority, r)
                    decision[q, r] = sp.sympify(by_class[name])/(5 if name in names[2:] else 1)
            assert decision*sp.ones(12, 1) == sp.ones(12, 1)
            result += outcomes*decision/12
        assert result.expand() == kernel(x, y)
