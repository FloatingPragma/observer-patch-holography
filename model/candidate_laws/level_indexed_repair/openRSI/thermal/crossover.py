"""Exact checks for clustered dates and the finite cold bound."""

from fractions import Fraction as Q
from math import ceil, factorial


def cancels(length, step):
    """Geometric sum with phase increment 2 pi times a rational step."""
    return step.denominator != 1 and (length * step).denominator == 1


def clustered():
    n, r, L = 177, 3, 2
    s = ceil(Q(n, r))
    count = r * s
    kappa = r - 1 + Q(s - 1, L * s)
    unit = kappa / (2 * r)
    period = 2 * r * L * s
    dates = [Q(b * L * s + j, L * s) / kappa for b in range(r) for j in range(s)]
    assert dates == sorted(set(dates)) and dates[0] == 0 and dates[-1] == 1
    assert all((period * unit * u).denominator == 1 for u in dates)

    # Energies in units kappa/(2r). Choose exp(-a unit) = 1/2.
    low = [2 * i for i in range(r)]
    high = [r * L * (2 * h + 1) + r - 1 for h in range(s)]
    gaps = [y - x for y in high for x in low]
    assert len(set(gaps)) == count and 0 < min(gaps) <= max(gaps) < period
    mult = [2**x for x in low]
    rows = sum(mult)
    z = Q(1, 2)
    Z = sum(g * z**x for g, x in zip(mult, low, strict=True)) + sum(z**y for y in high)
    weights = {m: (1 - z ** (period - m)) / (count * (1 - z**period)) for m in gaps}
    for m, p in zip(gaps, reversed(gaps), strict=True):
        assert m + p == period
        assert weights[m] > 0 and weights[m] + z**p * weights[p] == Q(1, count)
    assert sum((1 + z**m) * weights[m] for m in gaps) == 1

    # The uniform sum at a nonzero lag factors into two geometric sums.
    lags = {unit * (u - v) for u in dates for v in dates if u > v}
    assert all(cancels(s, 2 * r * L * t) or cancels(r, -2 * t) for t in lags)
    # Halving a within-cluster lag defeats both cancellations.
    t = unit * (dates[1] - dates[0]) / 2
    assert not cancels(s, 2 * r * L * t) and not cancels(r, -2 * t)

    # DFT row orthogonality and an upper bound on the squared Frobenius error.
    assert rows <= s and all(cancels(s, Q(k, s)) for k in range(1, rows))
    main = Z / (r * (1 - z**period))
    error = main / s * sum(g * z ** (2 * x) for g, x in zip(mult, low, strict=True))
    error *= sum(z ** (2 * (y - low[-1])) for y in high)
    assert error == main / s * sum(
        g * z ** (2 * (period - y + x))
        for y in high
        for g, x in zip(mult, low, strict=True)
    )
    assert main + error < 2 and 4 * main * error < (2 - main - error) ** 2
    assert rows + s == 80
    print("Clustered dates", n, "dimension", rows + s, "visibility > 1/2")


def cold():
    n, v = 177, Q(1, 2)
    h, delta, B = Q(7, 20), Q(11, 100), Q(11, 20)
    C = ceil(B / delta)
    assert C == 5 and 0 < h < h + delta < Q(1, 2) and h < B
    # Upper bounds on the three suppressed populations, uniform for a >= 28.
    H, D, tail = Q(1, 18000), Q(1, 21), Q(1, 4800000)
    for x, bound in ((h, H), (delta, D), (B, tail)):
        assert sum((28 * x) ** j / factorial(j) for j in range(41)) * bound > 1

    def leakage(q):
        return n * (q * H + n * tail) / v

    grouped = 1 - 4 * (h + delta) ** 2
    # Group q low destinations into C bins. This rules out q > C.
    assert all(leakage(q) < (q - C) * grouped for q in range(C + 1, n + 1))
    # Grouping even a single close pair now contradicts the same bound.
    assert leakage(C + 1) < Q(132, 1000) < grouped
    assert leakage(C) < Q(112, 1000) < grouped
    # With unique ground and spacing > delta, discard its incoming mass.
    discard = 2 * ((C - 1) * D + n * tail)
    assert leakage(C) + discard < Q(493, 1000) < 1 - 4 * h**2
    # The one-row construction attains n+1 at all these temperatures.
    assert 1 + Q(1, 2) / (1 - Q(1, 4)) < 1 / v
    for a in (28, 45, 900):
        assert a * Q(n - 1, n) >= 28 * delta and D < Q(1, 4)
        print("Cold dates", n, "a", a, "visibility >= 1/2, exact dimension", n + 1)


def clock():
    m, d, h, v = 89, 80, Q(7, 20), Q(1, 2)
    assert 20 * Q(118, 49) * h == Q(826, 49) > 16
    b = m * (m - 1) * Q(3, 1000) ** 2
    lhs = (m - d) * (1 - 4 * h**2)
    leakage = m * d / (v * 2**16)
    assert lhs == Q(459, 100) > 4 > leakage
    assert (1 + 4 * h**2) ** 2 * m * b < (4 - leakage) ** 2
    print("89 readings in T/20 exclude 80 levels even with error 0.003")


def check():
    clustered()
    cold()
    clock()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
