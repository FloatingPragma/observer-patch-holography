"""Exact checks for WALSH_FURTHER.md. Run python3 -IBS walsh_further.py."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

K0 = Q(23, 4)
D = range(4)
TRIPLES = tuple(combinations(D, 3))
LAMBDA = Q(7, 4)


def scalar_bounds():
    t = Q(".365")
    assert K0 * (3 * t - 1) > 2 * t * (1 - t)
    x = 1 / K0
    # t0 = a + b*x. The coefficients of t0+x*t0**2 are positive
    # and strictly decreasing. Multiply by 1-x to get the bound.
    a, b = Q(1, 3), Q(4, 27)
    terms = a, b + a**2, 2 * a * b, b**2
    assert all(v > u for v, u in zip(terms, terms[1:]))
    t0 = a + b * x
    assert 4 * t0 * (1 + t0 * x) * (1 - x) > Q("1.26")
    g = (1 + x / 3) * (1 - x)
    assert x / (2 * g) < Q(".1")
    assert 4 * g / (1 + 3 * x**2 / (4 * g)) > Q("3.4")
    assert Q(".708") ** 2 > Q(1, 2)
    assert K0 * (1 - Q(".708")) > 2 * Q(".74")
    assert K0 - Q("1.74") > 4


def basis(program, j):
    if not program:
        return tuple(Q(i == j) for i in D)
    return tuple(Q((-1) ** ((i & j).bit_count()), 2) for i in D)


def pair_geometry():
    # Doubling the Walsh columns gives signs. Rephase so their sum
    # vanishes on the missing coordinate, then take sum and difference.
    count = 0
    for j, other in combinations(D, 2):
        u = tuple(2 * x for x in basis(1, j))
        v = tuple(2 * x for x in basis(1, other))
        for m in D:
            sign = -u[m] * v[m]
            c = tuple((u[i] + sign * v[i]) / 2 for i in D)
            b = tuple((u[i] - sign * v[i]) / 2 for i in D)
            assert c[m] == 0 and abs(b[m]) == 1
            assert sum(x * x for x in c) == sum(x * x for x in b) == 2
            assert all(c[i] * b[i] == 0 for i in D)
            assert tuple((c[i] + b[i]) / 2 for i in D) == basis(1, j)
            assert tuple(sign * (c[i] - b[i]) / 2 for i in D) == basis(1, other)
            count += 1
    assert count == 24


def shifted_tests():
    p = K0 - 1
    d = Q("1.365")
    # Walsh test when the shift is positive.
    assert 1 + (d / 2) / (p + d / 2) < Q("1.13")
    assert Q(".317") ** 2 > Q(".74") - Q(".8") ** 2
    assert p / K0 * (Q(".8") - Q("1.13") * Q(".317")) ** 2 > Q(".16") > Q(".15")
    # Third standard label, one calculation for each possible shift.
    assert Q("2.828") ** 2 < 8 and Q(".861") ** 2 > Q(".74")
    for shift, cap, left, right in [
        ("0", ".8", ".948", ".960"),
        (".15", ".861", ".722", ".771"),
    ]:
        delta = Q(shift)
        assert 0 <= delta < Q(2, 3)
        assert K0 / (p + delta) < 2
        upper = K0 * (Q(4, 3) - delta) / (p + delta) - Q(2, 3)
        ratio = (p + d) / (p + delta)
        diff = Q("2.828") - (1 + ratio) * Q(cap)
        assert diff > 0
        lower = diff**2 / (1 + (ratio - 1) * Q(".74") / K0)
        assert upper < Q(left) < Q(right) < lower


def triple_geometry():
    # Inverse bound and an independent pivot check on all 144 matrices.
    gamma = Q(7, 2) / K0
    c = 2 - gamma
    assert c > Q(3, 2) - LAMBDA / (4 * (c + Q(3, 2) * LAMBDA))
    count = 0
    for left, right in product(TRIPLES, repeat=2):
        for i, j in product(left, right):
            terms = [
                (basis(prog, label), 1 + LAMBDA * (label == mark))
                for prog, labels, mark in [(0, left, i), (1, right, j)]
                for label in labels
            ]
            mat = [
                [sum(h * v[r] * v[s] for v, h in terms) - gamma * (r == s) for s in D]
                for r in D
            ]
            for r in D:
                assert mat[r][r] > 0
                for a, b in product(range(r + 1, 4), repeat=2):
                    mat[a][b] -= mat[a][r] * mat[r][b] / mat[r][r]
            count += 1
    assert count == 144


def three_ranges():
    assert Q(4, 27) < Q(".26")
    assert Q(".071") ** 2 > Q(".1") ** 2 / 2
    assert Q("1.64") ** 2 > Q(8, 3)
    target = 6 - 2 * Q("1.26")
    floor, scale = Q("3.5"), Q("3.4")
    a, b = Q(".5"), Q(".6")
    # x <= .5. In the penalty use x**2 <= .5*x.
    slope, offset = Q(".8"), Q(".036")
    assert Q(".9") - Q(".071") * (1 + LAMBDA) * a >= slope
    assert Q(".071") * (4 - floor) <= offset
    assert floor - LAMBDA * (offset / slope) ** 2 > Q("3.4818")
    lead = scale * slope**2 - LAMBDA
    assert lead > 0
    minimum = floor + scale * offset**2 - (scale * slope * offset) ** 2 / lead
    assert minimum > Q("3.4818") > target
    # .5 <= x <= .6. Check a concave quadratic at its endpoints.
    for x in (a, b):
        penalty = Q(".9") * x - Q(".071") * (4 - floor + (1 + LAMBDA) * x**2)
        assert penalty > Q(".72") * x
    assert scale * Q(".72") ** 2 > LAMBDA
    # x >= .6. Use the norm bound on both error vectors together.
    assert K0 / 2 + scale * (b - Q(".164")) ** 2 > Q("3.52") > target


def rate(r):
    return 2 * (1 + r**2) / (3 * (1 + r**2) - 2 * r)


def wrong(r):
    return 2 * r**2 / (3 * (1 + r**2) - 2 * r)


def visibility(r):
    return 1 - 4 * r**2 / (3 * (1 + r**2))


def root(n):
    unit = 10**13
    a = isqrt(n * unit**2)
    assert a**2 < n * unit**2 < (a + 1) ** 2
    return Q(a, unit), Q(a + 1, unit)


def endpoint():
    assert 9 * K0**2 - 4 * K0 + 4 == Q(4457, 16)
    assert 3 * K0 / 2 == Q(69, 8)
    for v in root(4457):
        r = (69 - v) / 38
        assert Q(".69382928") < rate(r) < Q(".69382929")
        assert Q(".99538613") < visibility(r) < Q(".99538614")
        assert Q(".68002396") < (v - 45) / 32 < Q(".68002397")
    # One rational attaining branch strictly between the new and old cuts.
    r = Q(1, 17)
    k = (1 - r**2) / (3 * r - r**2)
    assert K0 < k == Q("5.76") < 6
    s = rate(r) - k * wrong(r)
    assert 2 * s**2 + (3 * k / 2 - 3) * s + 1 - k == 0
    assert (1 - r) / (1 + r) == 1 - 2 * (1 - s) / k
    assert k / 2 * (1 / (k - 1 + s) + 1 / (k - 1 + 2 * s)) == 1
    # A table excluded at 23/4 and passing the entire family from six up.
    eta, loss = Q(".69375"), Q(".00159")
    w = 3 * loss / 2
    assert 0 < w < 3 * eta / 4
    assert eta - K0 * w == Q(".68003625") > (root(4457)[1] - 45) / 32
    assert eta - 6 * w == Q(".67944") < (root(304)[0] - 12) / 8
    assert wrong((18 - root(304)[0]) / 10) < w


def check():
    scalar_bounds()
    pair_geometry()
    shifted_tests()
    triple_geometry()
    three_ranges()
    endpoint()
    print("Walsh cutoff 23/4. Both shifts, 144 matrix bounds and score checks pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
