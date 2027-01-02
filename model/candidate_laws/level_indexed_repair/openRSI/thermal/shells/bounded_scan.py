"""Exact arithmetic for BOUNDED_SCAN.md. No observed transition is assumed."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb


def combine(*rows):
    out = defaultdict(F)
    for row in rows:
        for key, value in row.items():
            out[key] += value
    return {k: v for k, v in out.items() if v}


def scaled(row, a=1, shift=0):
    return {(p + shift, mode): F(a * value) for (p, mode), value in row.items()}


def derivative(row):
    """Differentiate Laurent terms in x times 1, cosine, or sine."""
    algebraic = {}
    oscillating = {}
    for (p, mode), coefficient in row.items():
        algebraic[p - 1, mode] = p * coefficient
        if mode == "cos":
            oscillating[p, "sin"] = -coefficient
        if mode == "sin":
            oscillating[p, "cos"] = coefficient
    return combine(algebraic, oscillating)


def dv(row):
    return scaled(derivative(row), F(1, 2), -1)


def kernel():
    def next_kernel(n, prior):
        return scaled(combine({(0, ""): 1}, scaled(prior, -1)), n * (n - 1), -2)

    k4 = next_kernel(4, {(-2, ""): 2, (-2, "cos"): -2})
    k6 = next_kernel(6, k4)
    assert k6 == {(-2, ""): 30, (-4, ""): -360, (-6, ""): 720, (-6, "cos"): -720}
    assert scaled(dv(dv(k4)), F(1, 6), 8) == {
        (2, ""): 4,
        (0, ""): -24,
        (0, "cos"): 24,
        (2, "cos"): -1,
        (1, "sin"): 9,
    }
    assert dv(dv(scaled(k6, shift=2))) == scaled(dv(dv(k4)), -30)

    # K4'' series ratio <= v/30 follows by coefficient comparison
    # in (j+1)(2j+10)(2j+9) - 30(j+3) for j>=0.
    for j in range(4):
        assert (j + 1) * (2 * j + 10) * (2 * j + 9) - 30 * (
            j + 3
        ) == 4 * j**3 + 42 * j**2 + 98 * j
    # Normalization and second moment of the min of six uniforms.
    for j, target in ((0, 1), (2, F(1, 28))):
        integral = sum(F(6 * (-1) ** k * comb(5, k), j + k + 1) for k in range(6))
        assert integral == target
    for c in (0, 1440):
        rational = {(-2, ""): 30, (-4, ""): -360, (-6, ""): c}
        # Derivative with respect to v, times -v^4/30.
        polynomial = scaled(dv(rational), F(-1, 30), 8)
        assert polynomial == {(4, ""): 1, (2, ""): -24, **({(0, ""): 144} if c else {})}


def bounds():
    a, b, c = 40, 41, 42
    first = F(b * b - a * a, c * c - a * a)
    second = F(a * a * (c * c - b * b), b * b * (c * c - a * a))
    assert first == F(81, 164) and second == F(83 * 1600, 164 * 1681)
    assert min(first, second) > F(12, 25)
    ceiling = F(9, 314)
    assert ceiling * 157 * F(2, 3) == 3
    # pi>3, and cosines at 3pi and 6pi are -1 and +1.
    v = F(81)
    adjacent = 30 / v - 360 / v**2 + 1440 / v**3
    outside = 30 / (4 * v) - 360 / (4 * v) ** 2
    upper = F(1, 3) + F(4, 9) * adjacent + F(2, 9) * outside
    assert upper < F(1, 2)
    # pi^2<10 for the alternative with no missed turns.
    lower = 1 - (F(4, 9) + F(2, 9) * 4) * F(90, 157**2 * 56)
    assert lower == 1 - F(30, 14 * 157**2) > F(9999, 10000)
    print("Three-sector upper and one-step lower bounds", upper, lower)


def phases():
    # A complex number is a rational pair. Scan ratios include
    # both phase quadratures, an unknown offset and either gain sign.
    for (u, v), b, (c, s) in product(
        [(1, 0), (0, 1), (F(3, 5), F(-4, 5))],
        [F(-1, 4), F(1, 3)],
        [(1, 0), (F(2, 5), F(-1, 2)), (0, 1)],
    ):
        assert u * u + v * v == 1 and c * c + s * s <= 1
        a = F(1, 2)
        p0, p90, p180 = a + b * u, a - b * v, a - b * u
        r0, r90 = a + b * (u * c - v * s), a - b * (v * c + u * s)
        baseline = (p0 + p180) / 2
        x, y = p0 - baseline, baseline - p90
        X, Y = r0 - baseline, baseline - r90
        assert (X * x + Y * y) / (x * x + y * y) == c
        assert (Y * x - X * y) / (x * x + y * y) == s
    for a, b, c, d, e in product((-1, 1), repeat=5):
        offset = F(a + c, 2)
        assert (a - offset) ** 2 + (offset - b) ** 2 <= 5
        assert (d - offset) ** 2 + (offset - e) ** 2 <= 8


def check():
    kernel()
    bounds()
    phases()
    print("Kernel derivatives, relative drops and phase subtraction pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
