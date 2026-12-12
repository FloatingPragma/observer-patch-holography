"""Rational enclosures for the radius, short-speed reading and finite probes."""

from fractions import Fraction as F
from math import factorial, isqrt


def root(x):
    scale = 10**16
    k = isqrt(int(x * scale**2))
    a, b = F(k, scale), F(k + 1, scale)
    assert a * a <= x < b * b
    return a, b


def budget(weights):
    # Pulse controller. Bright counts differ by at most .8 of a
    # division. Use min(w, (1.8e-12)^2/w) for each duration error.
    t = F(18, 10**13)
    absolute = F(2, 10**6)
    assert 2 * t * 65 * 8000 < absolute  # rising envelope, sd >= 1/64
    for n in (16, 32):
        for m in (2000, 4000, 8000):
            span = [
                F(sum(weights[i:]), sum(weights) * n * m)
                for i in range(1, len(weights))
            ]
            assert n * m * sum(min(x, t * t / x) for x in span) < absolute

    # Fourth derivative of the full Bloch rotation vs pulse factor.
    A, q = 20, F(3, 16)
    h = A**4 + 6 * A**3 * q + 3 * (A * q) ** 2 + 4 * A**2 * q * q + A * q**3
    assert h < 180000
    nonlinear = F(3, 2) * h / F(24 * 2000**3) * F(5, 8)
    # Absolute offsets divided by the electric rate a >= 1/2.
    error = 2 * nonlinear + F(5, 2) * absolute + 30 * F(1, 10**7) + F(2, 10**7)
    assert error < F(11, 10**6)
    assert 2 * error / (F(1, 2) / F(6, 5) ** 4 - error) < F(1, 10000)
    return F(1, 10000)


def cosine(x, hyperbolic):
    assert 0 <= x <= F(1, 10)
    y = x**2 * (1 if hyperbolic else -1)
    center = sum(y**i / factorial(2 * i) for i in range(5))
    err = F(1, 10**14)
    assert 2 * x**9 / factorial(9) < err
    return center - err, center + err


def finite(h, s, low, high, error):
    # The ratio increases in the inferred onset. The remaining
    # approximations are outward Taylor bounds in the indicated grid.
    grid = F(h)
    y = grid * F(str(s))
    ch = cosine(y / 2, True)
    sh2 = [(c - 1) / 2 for c in cosine(y, True)]
    sin_lo = (1 - cosine(grid * F(str(low)), False)[1]) / 2
    sin_hi = (1 - cosine(grid * F(str(high)), False)[0]) / 2
    assert 0 < sin_lo < sin_hi and sh2[0] > 0
    lower = ch[0] * sin_lo / (sin_lo + sh2[1]) - error
    upper = ch[1] * sin_hi / (sin_hi + sh2[0]) + error
    return lower, upper
