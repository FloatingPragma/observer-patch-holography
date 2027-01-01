"""Exact local tests for sharp scalar-clock volumes in solvable LQC."""

from fractions import Fraction as Q


def diagonal(v):
    return abs(v) * (abs(v + 2) + abs(v - 2))


def link_squared(v):
    """K[v,v+4]^2 in the orthonormal volume basis, with K = 16 Theta/kappa^2."""
    return (v + 2) ** 2 * abs(v * (v + 4))


def chain_tests():
    # Only zero and its incident edges and the -2 to 2 link can break the chain.
    assert [v for v in range(-100, 101) if not link_squared(v)] == [-4, -2, 0]
    for offset in (Q(1, 3), Q(1), Q(3, 2)):
        sites = [offset + 4 * n for n in range(-30, 31)]
        assert len(set(map(abs, sites))) == len(sites)
        assert all(link_squared(v) > 0 for v in sites)
        assert all(link_squared(v) == link_squared(-v - 4) for v in sites)
    d, d8 = diagonal(4), diagonal(8)
    b2 = link_squared(4)
    assert d == 32 and d8 == 128 and b2 == 1152
    # The Jensen lower bound is b/(sqrt(d8) + sqrt(d)), with d8=4d.
    assert d8 == 4 * d and b2 == 2**2 * 9 * d
    # |p''| <= 2(d + ||K|4>||); the norm squared is d^2+b^2.
    assert d < 80 and d**2 + b2 < (80 - d) ** 2


def low_bin(a, b):
    """Sharp probability and slope in units q for real a|a+> + b|a->."""
    assert a * a + b * b == 1
    return (a + b) ** 2 * Q(1, 2), a * a - b * b


def labelled(a, b, good, bad):
    """Two diagonal square-root filters followed by the sharp volume test."""
    assert good * good + bad * bad == 1 and good >= bad >= 0
    left = a * good, b * bad
    right = a * bad, b * good
    label = sum(x * x for x in left)
    hit = (sum(left) ** 2 + sum(right) ** 2) * Q(1, 2)
    return label, hit


def check():
    chain_tests()
    assert low_bin(1, 0) == (Q(1, 2), 1)
    assert low_bin(0, 1) == (Q(1, 2), -1)
    a, b = Q(4, 5), Q(3, 5)
    high, slope = low_bin(a, b)
    low, other = low_bin(a, -b)
    assert (high, low) == (Q(49, 50), Q(1, 50))
    assert slope == other == Q(7, 25)
    window = Q(1, 400)
    assert 2 * slope - 160 * window == Q(4, 25)
    assert high - low - 160 * window**2 == Q(959, 1000)
    # Rational points of the first octant of the unit circle.
    for n in range(42):
        t = Q(n, 100)
        good, bad = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
        assert labelled(1, 0, good, bad)[0] == 1 - bad**2
        assert labelled(0, 1, good, bad)[0] == bad**2
        p, first = labelled(a, b, good, bad)
        r, second = labelled(a, -b, good, bad)
        assert p == r
        assert high - first == second - low == Q(12, 25) * (1 - 2 * good * bad)
    # A fair label has identical filters I/sqrt(2), hence preserves both readings.
    for sign in (1, -1):
        assert 2 * (a + sign * b) ** 2 / 4 == low_bin(a, sign * b)[0]
    print("K at 4,8 | q >= 2 | common monotone window +/-1/400")
    print("P(4) 49/50 vs 1/50 | perfect labels cost at least 12/25")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
