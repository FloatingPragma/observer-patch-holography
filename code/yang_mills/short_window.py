"""Finite, phase-sensitive tests of the conformal magnetic-square comparison.

Use x=2rE and u=t/(2r). The aperture is the continuum exponential filter.
All electrical clock and gain calibrations are separate assumptions.
Complex numbers here are pairs of exact rational numbers.
"""

import json
from fractions import Fraction as F
from math import comb, factorial


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def conjugate(a):
    return a[0], -a[1]


def power(a, n):
    v = (F(1), F(0))
    for _ in range(n):
        v = times(v, a)
    return v


def reading(u):
    """Ordered overlap and -i times its derivative, with positive time sign."""
    r = F(1) / (1 + u * u)
    z = (r, u * r)
    return power(z, 8), times((8, 0), power(z, 9))


def polynomial(n):
    """Coefficients of sum_{k=0}^n (n+1-k) L^7_k(x) by ascending degree."""
    return [
        F(
            (-1) ** j * sum((n + 1 - k) * comb(k + 7, k - j) for k in range(j, n + 1)),
            factorial(j),
        )
        for j in range(n + 1)
    ]


def ideal(n):
    p = polynomial(n)

    def moment(a):
        return sum(
            x * y * factorial(7 + i + j + a)
            for i, x in enumerate(p)
            for j, y in enumerate(p)
        )

    return moment(1) / moment(0)


def weights(n, step):
    """Substitute sin(u x)/u and shift every delay by n u."""
    if step <= 0 or n < 0:
        raise ValueError("Use a positive delay and nonnegative degree")
    c = [(F(0), F(0)) for _ in range(2 * n + 1)]
    for k, a in enumerate(polynomial(n)):
        phase = power((F(0), -F(1) / (2 * step)), k)
        for j in range(k + 1):
            i = n + 2 * j - k
            c[i] = add(c[i], times(phase, (a * comb(k, j) * (-1) ** (k - j), 0)))
    return c


def quotient(c, step, reverse=False):
    readings = [reading(i * step) for i in range(len(c))]
    v = e = F(0)
    for i, a in enumerate(c):
        for j, b in enumerate(c):
            w = times(conjugate(a), b)
            g, h = readings[abs(j - i)]
            if (i > j) != reverse:
                g, h = conjugate(g), conjugate(h)
            v += times(w, g)[0]
            e += times(w, h)[0]
    if v <= 0 or e < 0:
        raise ArithmeticError("Invalid ordered form")
    sensitivity = sum(abs(r) + abs(t) for r, t in c) ** 2
    return v, e, sensitivity


def experiment(n, step):
    c = weights(n, step)
    v, e, b = quotient(c, step)
    vr, er, _ = quotient(c, step, True)
    if ideal(n) != F(40, n + 5):
        raise ArithmeticError("Laguerre quotient failed")
    # Sufficient absolute errors for complex covariance and slope entries
    # to put the energy quotient below 110 percent of its ideal value.
    target = F(44, n + 5)
    if e >= target * v:
        raise ArithmeticError("Refine the delays")
    radius = (target * v - e) / ((target + 1) * b)
    digits = 0
    while F(1, 10**digits) >= radius:
        digits += 1
    eps = F(1, 10**digits)
    upper = (e + b * eps) / (v - b * eps)
    return {
        "degree": n,
        "step": str(step),
        "span": str(2 * n * step),
        "ideal_rate": str(ideal(n)),
        "finite_rate": float(e / v),
        "reverse_filter_rate": float(er / vr),
        "digits_sufficient": digits,
        "upper_at_stated_precision": float(upper),
        "strict_ceiling": str(target),
    }


def report():
    return {
        "domain": "Continuum normalized centered magnetic square. Times in units of 2r, reported rate is 2rE. Synthetic ordered amplitudes and slopes, no finite apparatus assumed.",
        "readings": [experiment(n, F(1, 256)) for n in (1, 2, 4, 8, 12, 16, 24, 32)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
