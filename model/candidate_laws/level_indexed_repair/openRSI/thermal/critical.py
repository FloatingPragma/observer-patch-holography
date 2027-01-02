"""Finite checks of the two groups of dates at the thermal transition."""

from cmath import exp
from fractions import Fraction as Q
from math import pi, sin, sqrt


def geometry(m, paired):
    L = m**3
    H = Q(L, L + m - 1)
    x = 1 / (2 * H)
    P = L / H
    times = [k / P for k in (*range(m), *range(L, L + m))]
    assert times[0] == 0 and times[-1] == 1 and len(set(times)) == 2 * m
    assert H * x == Q(1, 2) and (H * P) % m == 0
    assert all((P * u).denominator == 1 for u in times)
    f = {
        (j, sign): P * (1 + Q(j, m)) + sign * x / 2
        for j in range(m)
        for sign in (-1, 1)
    }
    assert len(set(f.values())) == 2 * m and min(f.values()) > x
    for (j, sign), gap in f.items():
        assert ((gap + f[-j % m, -sign]) / P).denominator == 1
        assert f[j, 1] - f[j, -1] == x
        for (k, other), second in f.items():
            if sign != other:
                assert (gap - second) * H % 1 == Q(1, 2)
            elif j != k:
                step = (gap - second) / P
                assert step.denominator != 1 and (m * step).denominator == 1

    # Compare the phase outer products before and after a shift.
    # The shift acts only on the lower gap of the paired destinations.
    def phase(t):
        return exp(2j * pi * float(t % 1))

    freq = [f[j, -1] for j in range(paired)]
    shift = Q(1, 20)
    error = 0.0
    for u in times:
        for w in times:
            entry = sum(phase(gap * (u - w)) for gap in freq) / len(times)
            error += abs((phase(shift * (u - w)) - 1) * entry) ** 2
    block = 2 * paired * sin(pi * float(H * shift)) ** 2
    assert abs(sqrt(error) - sqrt(block)) <= 4 * pi * float(shift * (1 - H)) * sqrt(
        paired
    )
    assert error > 0


def check():
    for m in (4, 8, 16):
        for paired in (m // 2, m):
            geometry(m, paired)
    # At C=1 and v=1/2, the derivative stays negative through y=1/2.
    v = y = Q(1, 2)
    assert v / (1 - v * y) ** 2 < 1
    r = v * y / (1 - v * y)
    assert 0 < r < y and 1 - y + r == Q(5, 6)
    assert (1 + r) * y / r == 1 / v > (1 + r) * (1 - y)
    print("Two groups of dates, complementary gaps, error control, limiting ratio 5/6")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
