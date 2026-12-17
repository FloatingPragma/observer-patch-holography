"""Realize the two signed source comparisons by a finite set of Weyl words.

Each arm uses a compact six-seam test on one face and its own reference.
After averaging the two polarities the calibrated overlap is cosh(t*z).
Interpolation in t² isolates the second and fourth powers through degree 24.
"""

import json
from fractions import Fraction as Q
from functools import cache
from math import factorial, sqrt

import numpy as np

from .seam_window import root

GAIN = 4096
STRENGTHS = tuple(Q(j, 4) for j in range(13))


def coefficients(target):
    result = []
    for t in STRENGTHS:
        # Lagrange polynomial in the squared amplitude.
        p = [Q(1)]
        for s in STRENGTHS:
            if t == s:
                continue
            p = [
                (u - s * s * v) / (t * t - s * s)
                for u, v in zip([0, *p], [*p, 0], strict=True)
            ]
        result.append(p[target])
    return result


def moment(weights, k):
    return sum(a * t ** (2 * k) for t, a in zip(STRENGTHS, weights, strict=True))


def exp_upper(x):
    # Positive Taylor series and a geometric bound after term 47.
    assert 0 <= x <= Q(9, 2)
    return sum(x**k / factorial(k) for k in range(48)) + 2 * x**48 / factorial(48)


def budget(i):
    d = coefficients(i)
    for k in range(13):
        assert moment(d, k) == int(k == i)
    factor = factorial(2 * i)
    mass = root(factor) * sum(
        abs(c) * exp_upper(t * t / 2) for c, t in zip(d, STRENGTHS, strict=True)
    )
    l1 = sum(abs(c) for c in d)
    # Squared vector-norm remainder, plus majorant for k >= 48.
    tail = sum(moment(d, k) ** 2 / factorial(2 * k) for k in range(13, 48))
    tail += 2 * l1**2 * Q(3**192, factorial(96))

    # For |z| <= 2.1 each numerator term of the actual overlap
    # has a sharper factorial bound than the vector remainder.
    def bound(k):
        return abs(moment(d, k)) * Q(21, 10) ** (2 * k) / factorial(2 * k)

    error = sum(bound(k) for k in range(13, 36)) + 2 * l1 * Q(63, 10) ** 72 / factorial(
        72
    )
    return mass, root(factor * tail), root(factor) * error


@cache
def high(i):
    d = coefficients(i)
    return np.array([float(moment(d, k) / factorial(2 * k)) for k in range(13, 27)])


def source_means(z, w):
    """Finite-arm values via the even series after exact low-order cancellation."""
    assert np.max(abs(z)) <= 1.05
    chi = 1 / sqrt(1 + 2 * abs(w) ** 2)
    powers = np.array([sqrt(2), 2.0])[:, None] * z[..., None, :]
    # Evaluate the remaining finite-word terms stably instead of
    # subtracting large nearly equal hyperbolic cosines.
    t = powers**2
    correction = np.polynomial.polynomial.polyval(
        t, -sqrt(2) * high(1) + w * sqrt(48) * high(2)
    )
    return chi * (-t / sqrt(2) + w * t**2 / sqrt(12) + t**13 * correction) / GAIN


def make():
    rows = []
    for i in [1, 2]:
        mass, tail, error = budget(i)
        rows.append(
            {
                "power": 2 * i,
                "coefficients": [[q.numerator, q.denominator] for q in coefficients(i)],
                "mass_ceiling": int(mass) + 1,
                "norm_error_1e12": int(tail * 10**12) + 1,
                "overlap_error_1e15": int(error * 10**15) + 1,
            }
        )
    assert sum(r["mass_ceiling"] for r in rows) < GAIN
    return {
        "strength_step": "1/4",
        "maximum": 3,
        "controls": 25,
        "scale": GAIN,
        "channels": rows,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
