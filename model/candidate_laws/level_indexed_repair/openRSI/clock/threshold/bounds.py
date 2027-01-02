"""Exact sign certificates for the clock bounds, with no floating-point library."""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

A = Q(1, 2)
CENTRES = (82, 90, 94, 110, 118, 126)


@lru_cache(None)
def data(p, width=A):
    # sinh(sqrt(p)*a)/sqrt(p) and cosh(sqrt(p)*a).
    assert 0 < p < Q(1, 500)

    def enclosure(parity):
        def term(i):
            return p**i * width ** (2 * i + parity) / factorial(2 * i + parity)

        small = sum(term(i) for i in range(5))
        # All remaining term ratios are bounded by p*a*a.
        return small, small + term(5) / (1 - p * width * width)

    lo, hi = enclosure(1)
    c, C = enclosure(0)
    assert p * hi**2 < 1

    def angle(x, n):
        return x * sum((-p * x * x) ** j / (2 * j + 1) for j in range(n))

    # Monotonicity of atan and the alternating series bound.
    return (angle(lo, 4), angle(hi, 5)), (c, C), (p * lo, p * hi)


def arrival(x, p):
    assert x >= A
    left, right = data(p)[0]
    (lo, hi), (c, C), (m, M) = data(p, 2 * A)
    y = x - A

    def tail(c, m, n):
        v = m * y / c
        assert 0 <= v < 1
        return y / c * sum((-v) ** j / (j + 1) for j in range(n))

    # Integral of 1/(c+m*t) decreases in either argument.
    return lo - right + tail(C, M, 10), hi - left + tail(c, m, 11)


def limits(turn, d, p):
    before, after = turn - 3, 198 - turn
    span = before + d
    early = tuple((span - 1 - A + v) / span for v in data(p)[0])
    late = tuple(v / (after - d) for v in arrival(after + 1 - d, p))
    return early, late


def certify(d, low, high):
    # Show that the two outside comparisons at turn 82 cross in this bracket.
    left, right = limits(82, d, low)
    assert left[1] < right[0]
    left, right = limits(82, d, high)
    assert left[0] > right[1]
    # For the whole range up to the smaller endpoint, no other constraint
    # binds first. Include every possible intermediate turn, even unused ones.
    for turn in CENTRES:
        early, late = limits(turn, d, high)
        assert early[1] < 1
        if turn != 82:
            assert early[1] < late[0]
        for i in range(1, 199 - turn):
            x = i - d
            upper = x if x < A else arrival(x, high)[1]
            assert upper / (x + 1) < late[0]
    print(
        "delta",
        d,
        "supremum times 10^9 strictly between",
        low * 10**9,
        "and",
        high * 10**9,
    )


def check():
    lo = Q(372674, 10**9)
    hi = lo + Q(1, 10**9)
    certify(Q(3, 4), Q(372247, 10**9), Q(372248, 10**9))
    certify(Q(1), lo, hi)
    # The upper threshold at d=1 is also a ceiling for every physical d.
    assert limits(82, A, hi)[1][0] > Q(98, 100)
    assert 1 / (1 + lo * 116) < Q(96, 100)
    assert 1 + A - data(hi)[0][0] < Q(101, 100)
    assert Q(2, 100) / 116 > Q(101, 100) / 79**2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
