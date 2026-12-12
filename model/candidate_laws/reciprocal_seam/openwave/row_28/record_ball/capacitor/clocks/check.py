"""Rational enclosures for the one-clock controls. Only the final display rounds."""

from fractions import Fraction as F
from math import comb, isqrt

INNER, OUTER = F(1, 6), F(7, 36)
TERMS = 16


def label(y):
    """Bounds on sqrt(y) and atanh(sqrt(y))."""
    unit = 10**17
    root = isqrt(y.numerator * unit**2 // y.denominator)
    lo, hi = F(root, unit), F(root + 1, unit)
    series = sum(y**j / (2 * j + 1) for j in range(TERMS))
    tail = y**TERMS / ((2 * TERMS + 1) * (1 - y))
    return lo, hi, lo * series, hi * (series + tail)


def time(n, r):
    """Integrate the finite geometric sum by expanding each polynomial."""
    e = OUTER / (n - 2)
    total = F(0)
    for j in range(TERMS):
        for i in range(j + 1):
            degree = 2 * j + (n - 2) * i + 1
            total += (
                comb(j, i) * (OUTER + e) ** (j - i) * (-e) ** i * r**degree / degree
            )
    return total, total + r * OUTER**TERMS / (1 - OUTER)


def ratio(n, lower, upper):
    """Certify a bracket at a fixed time ratio, then enclose actual/target."""
    x0, x1, u0, u1 = label(INNER)
    y0, y1, v0, v1 = label(OUTER)
    b0, b1 = time(n, F(1))
    assert 0 < lower < upper < 1
    assert time(n, lower)[1] * v1 < b0 * u0
    assert time(n, upper)[0] * v0 > b1 * u1
    lo = (1 / upper - 1) * b0 / (v1 * (1 / x0 - 1 / y1))
    hi = (1 / lower - 1) * b1 / (v0 * (1 / x1 - 1 / y0))
    return lo, hi


def check():
    # The radius brackets are guesses verified by the inequalities above.
    for n, lower, upper in [(4, 925297577, 925297578), (64, 925937565, 925937566)]:
        lo, hi = ratio(n, F(lower, 10**9), F(upper, 10**9))
        assert lo <= hi
        assert 1 < lo if n == 4 else hi < 1
        print(f"n={n}: [{lo * 10**7 // 1}, {-(-hi * 10**7 // 1)}] / 10000000")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
