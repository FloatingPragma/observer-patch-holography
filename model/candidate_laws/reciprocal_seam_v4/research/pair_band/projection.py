"""Exact integrated weights and uniform relative-range bounds for two singles."""

from functools import cache
from math import comb, sqrt

import sympy as sp
from sympy.polys.domains import ZZ_I, QQ_I
from sympy.polys.rings import ring

SHARP = {(0, 1): 1}
# Fixed eight-seat preparation. Integers are rounded after a variational
# search in the integrated two-body projector, never fitted to a trajectory.
PACKET = {
    (0, 2): 1 - 1j,
    (0, 3): -1 + 1j,
    (1, 2): 2 + 1j,
    (1, 3): -3 - 1j,
    (1, 4): 1,
    (2, 3): -4 + 4j,
    (2, 4): -4j,
    (3, 4): 8,
    (3, 5): -4j,
    (3, 6): 1,
    (4, 5): -4 + 4j,
    (4, 6): -3 - 1j,
    (4, 7): -1 + 1j,
    (5, 6): 2 + 1j,
    (5, 7): 1 - 1j,
}


def moving():
    # Low-price mode at t=(1+sqrt(5))/2. Round the first eight relative
    # amplitudes to Gaussian integers on a scale of 100.
    table = (
        [100, 72 + 117j, 45j, -52 + 32j, -20, -14 - 23j, -9j, 10 - 6j],
        [-45 + 89j, -28 + 17j, -40 - 20j, -8 - 12j, 9 - 18j, 6 - 3j, 8 + 4j, 2 + 2j],
    )
    return {
        (x, x + d): (-1) ** (x // 2) * min(x // 2 + 1, 16 - x // 2) * v
        for x in range(32)
        for d, v in enumerate(table[x % 2], 1)
    }


MOVING = moving()
SEVEN = {
    (0, 1): -1 - 1j,
    (0, 2): 2 - 1j,
    (0, 3): -1j,
    (0, 4): 1,
    (1, 2): 1 + 2j,
    (1, 3): 1,
    (1, 4): 1j,
}
PREPARATIONS = {"sharp": SHARP, "seven": SEVEN, "packet": PACKET, "moving": MOVING}
IMAG = sp.I
z = sp.Symbol("z")
B = z + 1
C = z + 1 - IMAG


def ratio(x, y):
    """Amplitude relative to (0,1), z = it. No rapidity singularities."""
    if not 0 <= x < y:
        raise ValueError("Need ordered nonnegative indices")
    j, p = divmod(x, 2)
    m, r = divmod(y - x - 1, 2)
    central = ((B - 2) * (C - 2) / (B * C)) ** j
    gap = (z * (z - IMAG) / (B * C)) ** m
    return central * gap * ((C - 2) / C) ** p * ((z - IMAG) / B if p else z / C) ** r


# Exact Gaussian integer polynomials. B and C are the two denominator
# factors of the ratios. Clear both to the same power before integrating.
_ring, X = ring("X", ZZ_I)
junit = ZZ_I(0, 1)


@cache
def numerator(launch):
    prep = PREPARATIONS[launch]
    norm = sum(int(v.real) ** 2 + int(v.imag) ** 2 for v in prep.values())
    power = max(y // 2 + 1 for _, y in prep)
    b, c = X + 1, X + 1 - junit
    total = _ring.zero
    for (x, y), v in prep.items():
        cell, p = divmod(x, 2)
        m, r = divmod(y - x - 1, 2)
        e = power - cell - m - r * p
        f = power - cell - m - p - r * (1 - p)
        assert min(e, f) >= 0
        part = ((b - 2) * (c - 2)) ** cell * (X * (X - junit)) ** m * (c - 2) ** p
        if r:
            part *= X - junit if p else X
        total += part * b**e * c**f * ZZ_I(int(v.real), -int(v.imag))
    return total, power, norm


def _residue(poly, root, poles):
    # Coefficient of u^(d-1) in the regular part at X = root + u.
    d = poles[root]
    coeffs = [ZZ_I.zero] * d
    for k in range(poly.degree(), -1, -1):
        coeffs = [
            root * v + a
            for v, a in zip(
                coeffs, [poly.get((k,), ZZ_I.zero)] + coeffs[:-1], strict=True
            )
        ]
    coeffs = list(map(QQ_I.convert, coeffs))
    for other, n in poles.items():
        if root != other:
            delta = QQ_I.convert(root - other)
            series = [
                (-1) ** k * comb(n + k - 1, k) * delta ** (-n - k) for k in range(d)
            ]
            coeffs = [
                sum((coeffs[idx] * series[k - idx] for idx in range(k + 1)), QQ_I.zero)
                for k in range(d)
            ]
    return coeffs[-1]


@cache
def weight(launch, m=0):
    """Squared norm on the two bands with at least 2m empty sites between tags."""
    num, power, norm = numerator(launch)
    num = num * (X * (X - junit)) ** m
    adjoint = _ring.from_dict(
        {(k,): (-1) ** k * ZZ_I(v.x, -v.y) for (k,), v in num.items()}
    )
    d = power + m + 1
    poles = {root: d for root in (ZZ_I(-1), ZZ_I(-1, 1), ZZ_I(1), ZZ_I(1, 1))}
    poly = num * adjoint
    result = (
        2
        * (_residue(poly, ZZ_I(-1), poles) + _residue(poly, ZZ_I(-1, 1), poles))
        / QQ_I(norm)
    )
    assert result.y == 0 and 0 < result.x < 1
    return sp.Rational(result.x)


def lower(launch, m):
    p, e = weight(launch), weight(launch, m)
    return max(0, sqrt(p - e) - sqrt(e * (1 - p) / p)) ** 2


def certifies(launch, m, bound):
    """Compare the two-projection estimate to a rational without rounding."""
    p, e = weight(launch), weight(launch, m)
    a, b = p - e, e * (1 - p) / p
    return bool(a > b and a + b > bound and (a + b - bound) ** 2 > 4 * a * b)
