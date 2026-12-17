"""A compact comparison of electric differences on the regular triangular lattice.

Two arrays approximate the same scalar detector at signed depth 1/2.
No spatial interpolation and no measurement of an absolute scalar. The
numbers in this file are deterministic bounds on calculated comparisons.
"""

import json
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt

from mpmath import mp

CTX = mp.clone()
CTX.dps = 48
D = 2**16
T = 2**16
L = 256
WIDTHS = [Q(3, 8), Q(1, 2), Q(3, 4), Q(1)]
RADII = [Q(1, 32), Q(3, 8), Q(5, 8)]
SCALE = 2**22
COSINES = [Q(n, 2) for n in [2, 1, -1, -2, -1, 1]]
SQ = 10**24


def root(x):
    """Upper rational square root."""
    x = Q(x)
    return Q(isqrt((SQ * SQ * x.numerator) // x.denominator) + 1, SQ)


def nearest(x):
    v = isqrt(int(x))
    return v + int(x > (Q(v) + Q(1, 2)) ** 2)


def rings(h, short=False):
    # Six rotated copies of (n,0) on L, of (n,n) on R.
    d = 128 if short else D
    dr2 = Q(6 if h == "L" else 18, d**2)
    radii = [Q(1, 8), *RADII[1:]] if short else RADII
    return dr2, [nearest(r * r / dr2) for r in radii]


def kernels(h, short=False):
    unit, arms = rings(h, short)
    sites = list(product(arms, WIDTHS))
    d = [(s + Q(1, 2)) ** 2 + unit * i * i + Q(1, 4) for i, s in sites]
    gram = [
        [
            [(s + u) ** 2 + unit * (i * i + j * j - 2 * c * i * j) for c in COSINES]
            for j, u in sites
        ]
        for i, s in sites
    ]
    return sites, d, gram


def real(x):
    return CTX.mpf(x.numerator) / x.denominator


def power_mean(row, k, positive):
    if k % 2 == 0:
        return sum(1 / x ** (k // 2) for x in row) / 6
    hi = sum(root(1 / x**k) for x in row) / 6
    return hi if positive else hi - Q(1, SQ)


def weights(h, n, short=False):
    # The two blocks use the normalized tensor v^2 and sqrt(2)*v^4.
    sites, d, g = kernels(h, short)
    p = n // 2
    b = [(2 * s) ** p for _, s in sites]
    a = CTX.matrix(
        [
            [
                real(b[i] * b[j] * p * power_mean(cell, n, True))
                for j, cell in enumerate(row)
            ]
            for i, row in enumerate(g)
        ]
    )
    rhs = CTX.matrix([real(b[i] / x**p) for i, x in enumerate(d)])
    sol = CTX.lu_solve(a + CTX.eye(len(d)) * CTX.mpf("0.000004"), rhs)
    return [int(CTX.nint(c * SCALE)) for c in sol]


def block(h, n, bank):
    # Kernel residual, filter cost and the lower tensor powers needed
    # when subtracting the common temporal reference, with directed rounding.
    sites, d, g = kernels(h)
    b = [
        Q(a, SCALE) * (2 * s) ** (n // 2) for a, (_, s) in zip(bank, sites, strict=True)
    ]

    def square(k):
        return sum(
            b[i] * b[j] * power_mean(cell, k, b[i] * b[j] >= 0)
            for i, row in enumerate(g)
            for j, cell in enumerate(row)
        )

    s = n // 2
    residual = s * square(n) - 2 * sum(z / x**s for z, x in zip(b, d, strict=True))
    ref = root(Q(44, 21 * T))
    cost = sum(abs(Q(c, SCALE)) for c in bank)
    gap = root(s) * sum(
        comb(n, j) * ref**j * root(square(n - j)) for j in range(1, n + 1)
    )
    return residual, gap, cost


def single_leg():
    # Compare the true single-leg multiplier, embedded by its exact
    # lattice measure, with the continuum leg minus a common triangular
    # reference. Use only finite inequalities and rational arithmetic.
    a2 = Q(6, D * D)
    assert 64 * a2 * L**2 < 1
    assert sum(Q(32**j, factorial(j)) for j in range(50)) > 10**13
    # Exponential on [0,L], including the oscillator normalization.
    smooth = a2 * (root(24 / Q(45, 64) ** 5) + Q(3, 2) * root(720 / Q(45, 64) ** 7))
    # The normalization and phase change of the triangular reference.
    ref = a2 * (Q(40, T) * root(Q(L**3, 3)) + Q(40, T * T) * root(L))
    # Tails on the rest of the plane and exponentially small images.
    tail = Q(1, 10**11) + Q(130, T**2) * root(Q(1, 3 * L**3))
    # Cauchy taper, its mass correction and translating the reference.
    taper = Q(40, T) * root(Q(1, T))
    return root(2) * (smooth + ref + tail + taper)


def ceiling(x):
    return -((-x.numerator * 10**9) // x.denominator)


def certify(home):
    bank = [weights(home, n) for n in (2, 4)]
    blocks = [block(home, n, c) for n, c in zip((2, 4), bank, strict=True)]
    price = sum(b[2] for b in blocks)
    distance = root(1 + sum(b[0] for b in blocks))
    reference = root(sum(b[1] ** 2 for b in blocks))
    leg = single_leg()
    # Normalized compact leg has norm at most 1.02, also after translation.
    assert root(Q(88, 21 * T)) + leg < Q(2, 100)
    error = leg * sum(
        b[2] * root(n // 2) * n * Q(102, 100) ** (n - 1)
        for n, b in zip((2, 4), blocks, strict=True)
    )
    # Ratio of signed means through the two finite strengths.
    meter = sum(b[2] * Q(120, 10**6) for b in blocks)
    parts = [distance, reference, error, meter]
    return {
        "radii_steps": rings(home)[1],
        "weights": bank,
        "sum_moduli_ceiling": int(price) + 1,
        "leg_billionths": ceiling(leg),
        "errors_billionths": list(map(ceiling, parts)),
        "total_billionths": ceiling(sum(parts)),
    }


def make():
    return {
        "scope": "Bounds for signed means on the infinite regular lattice, finite temporal support",
        "temporal_radius": T,
        "writes_per_unit": D,
        "denominator": SCALE,
        "homes": {h: certify(h) for h in ("L", "R")},
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
