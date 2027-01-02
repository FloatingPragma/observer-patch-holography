"""Rational enclosures for a synthetic oblique-ray comparison, with nonzero errors."""

from fractions import Fraction as Q
from math import comb

h = Q(10, 9)
mass = (1 - 1 / h**2) / 2
c, b = Q(4, 3), Q(2)


def integral(s, inner, outer, n, scale=h, M=mass):
    # z=1/R. W*=scale² z²(1-2Mz) increases in z and is bounded by one.
    lo, hi = 1 / outer, 1 / inner
    assert 3 * M < 1 and scale**2 * (1 - 2 * M) == 1
    value = 0
    for k in range(n):
        area = sum(
            comb(k, j)
            * (-2 * M) ** j
            * (hi ** (2 * k + j + 1) - lo ** (2 * k + j + 1))
            / (2 * k + j + 1)
            for j in range(k + 1)
        )
        value += scale * comb(2 * k, k) * (s * scale / 2) ** (2 * k) * area
    return value, value + scale * (hi - lo) * s ** (2 * n) / (1 - s * s)


def example(eps):
    s = Q(1, 20)
    lows, highs = zip(integral(s, Q(1), c, 6), integral(s, c, b, 6))
    total = sum(highs)
    upper = (1 + eps) * total
    small = min(lows) * (1 - eps)
    Wb = h * h * (1 - 2 * mass / b) / (b * b)
    U = max(1, Wb + upper**2)
    chi = Q(998, 1000)
    assert 0 < chi and chi * chi <= 1 - s * s * U
    ratio = b * b * (1 + eps) * max(highs) / (chi * small)
    K = h * (b - 3 * mass)
    constant = (6 + 4 * ratio) * (K + b * b * upper)
    factor = 3 * s * s * upper * constant / (chi * chi)
    assert factor < 1
    alpha = eps / (1 - factor)
    m = 3 * total * alpha
    D = constant * m
    assert eps + (1 + eps) * s * s * D / (chi * chi) == alpha
    assert alpha < 1
    dz = (K + b * b * upper) * m * b * b / (chi * small) + b * b * m
    z0 = h * (3 * mass - c)
    N2 = h * h * (1 - 2 * mass / c)
    vs = [h * (1 - alpha), h * (1 + alpha)]
    first = [N2 / v**2 / c for v in vs]
    second = [(z0 + d) / (v * c * c) for d in (-dz, dz) for v in vs]
    low, high = min(first) + min(second), max(first) + max(second)
    reference = mass / c**2
    assert low <= reference <= high

    # Held comparison uses a new launch direction, with a straight-ray control.
    t = Q(1, 2)
    floor = Q(86, 100)
    assert 0 < floor and floor * floor <= 1 - t * t * U
    start, end = integral(t, Q(1), b, 20)
    error = t * (m / floor + t * t * D * upper / floor**3)
    bent = t * start - error, t * end + error
    straight = t * integral(t, Q(1), b, 20, Q(1), Q(0))[1]
    assert straight < Q(271, 1000)
    print(
        "epsilon, contraction, acceleration, sweep",
        float(eps),
        float(factor),
        tuple(map(float, (low, high))),
        tuple(map(float, bent)),
    )
    if eps == 0:
        assert D == 0 and low == high == reference and error == 0
    else:
        assert Q(5, 100) < low < high < Q(6, 100)
        assert Q(29, 100) < bent[0] < bent[1] < Q(32, 100)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    example(Q(0))
    example(Q(1, 100000))
