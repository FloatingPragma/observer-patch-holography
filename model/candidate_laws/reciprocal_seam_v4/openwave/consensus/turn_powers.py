"""A finite upper bound for approximating any one joint phase with v4 turns."""

from fractions import Fraction
from functools import lru_cache
from math import asin, atan2, cos, gcd, pi, sin, sqrt

import numpy as np

# A checked rational approximation to acos(1/16384)/(2 pi).
P, Q = 940703404151, 3762959830876
Z = 13143 / sqrt(16384**2 - 1)
LIMIT = Fraction(104, 10**14)


def arctan(x):
    v = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(28))
    return v, v + x**57 / 57


@lru_cache
def angles():
    a, b = arctan(Fraction(1, 5))
    c, d = arctan(Fraction(1, 239))
    lo, hi = 16 * a - 4 * d, 16 * b - 4 * c
    # 2 pi x = pi/2 - arcsin(1/16384), coefficients bounded by 1.
    x = Fraction(1, 16384)
    t = x + x**3 / 6 + 3 * x**5 / 40 + 5 * x**7 / 112 + 35 * x**9 / 1152
    low, high = lo / 2 - t - x**11 / (1 - x * x), hi / 2 - t
    # Enclose one full Q-step residual in radians, with rational arithmetic.
    r0, r1 = Q * low - 2 * P * hi, Q * high - 2 * P * lo
    return r0, r1, hi / Q + max(abs(r0), abs(r1))


def split(phi):
    d = 2 * Z**2 - 1
    b = asin(sin(phi) / (2 * Z))
    a = (atan2((1 + d) * sin(b), cos(phi)) - atan2(d * sin(b), cos(b))) / 2
    return a, b


def count(angle):
    t = round(Q * angle / (2 * pi))
    return (t * pow(P, -1, Q)) % Q


def counts(phi):
    a, b = split(phi)
    return [count(a), count(b), count(a)]


def actual_angle(k):
    # Direct floating evaluation of k*acos(1/16384) loses useful precision.
    r0, r1, _ = angles()
    return 2 * pi * (k * P % Q) / Q + float(k * (r0 + r1) / (2 * Q))


def bounds(rounds, n):
    if gcd(P, Q) != 1 or angles()[2] >= LIMIT:
        raise ArithmeticError("power certificate")
    pulses = 2 * (2 * n - 1) * rounds * 2  # two profiles on a history, two passes
    phases = 32 * pulses
    return dict(
        numerator=P,
        denominator=Q,
        one_rotation=float(angles()[2]),
        one_phase=float(3 * LIMIT),
        phases=phases,
        additional_tv=float(phases * 3 * LIMIT),
        max_four_site_turns=phases * (3 * (Q - 1) * 228 + 4),
        example_pi_over_4=counts(pi / 4),
    )


def rotation(u, t):
    return cos(t) * np.eye(2) + 1j * sin(t) * u
