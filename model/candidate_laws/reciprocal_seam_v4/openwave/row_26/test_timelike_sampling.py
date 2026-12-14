"""Finite positive survey. Rational envelopes certify the angular discretisation."""

from fractions import Fraction as F
from itertools import product
from math import comb, sqrt

import numpy as np
from sympy import Poly, symbols
from .test_timelike_rays import cartesian

# Rounded launch sine squared and probability weights. No assumed quadrature exactness.
A = [F(x, 10**12) for x in (62665750637, 301051987582, 623775485547, 894859717411)]
W = [F(x, 10**12) for x in (228543803422, 378791018594, 294144398146, 98520779838)]
P = (
    10085784,
    7185327,
    160498851,
    -729597217,
    872595668,
    74319118,
    -728302635,
    338856443,
)
D = (7807502, 12783331, -6789803, -700507280, 1962732685, -1951175995, 670897612)
z = symbols("z")


def positive(poly):
    """Prove positivity by Bernstein subdivision on [0,1]."""
    c = list(map(F, reversed(Poly(poly, z).all_coeffs())))
    n = len(c) - 1
    bern = [
        sum(c[j] * F(comb(i, j), comb(n, j)) for j in range(i + 1))
        for i in range(n + 1)
    ]

    def check(b, depth):
        if min(b) > 0:
            return
        assert depth < 12
        left, right = [], []
        while b:
            left.append(b[0])
            right.append(b[-1])
            b = [(x + y) / 2 for x, y in zip(b, b[1:])]
        check(left, depth + 1)
        check(right[::-1], depth + 1)

    check(bern, 0)


def test_envelopes():
    h = 2 - (1 + F(2, 5) * z * (1 - z)) ** 2
    y = z * h
    g = y.diff(z)
    positive(g - F(68, 100))
    # Check values and derivatives wrt Y by clearing positive factors.
    for coeff, num, den, eps, slope in [
        (P, 1 + 0 * z, g, F(9, 1000), 2),
        (D, -h.diff(z), h * g, F(2, 100), 5),
    ]:
        approx = sum(F(v, 10**7) * y**j for j, v in enumerate(coeff))
        for sign in (-1, 1):
            positive(eps * den + sign * (num - approx * den))
            positive(
                slope * g * den**2 + sign * (num.diff(z) * den - num * den.diff(z))
            )


def test_weights():
    assert all(0 < a < 1 for a in A) and min(W) > 0 and sum(W) == 1
    exact = F(1)
    for j in range(8):
        # Normalized integral of a^j sqrt(1-a).
        measured = sum(w * a**j for a, w in zip(A, W, strict=True))
        assert abs(measured - exact) < F(2, 10**12)
        exact *= F(2 * j + 2, 2 * j + 5)
    for coeff in [P, D]:
        assert sum(map(abs, coeff)) < 600 * 10**7


def survey(lam, q):
    a, w = map(lambda x: np.array(x, float), (A, W))
    time, angle = np.array([cartesian(lam, q, b) for b in np.sqrt(a)]).T
    wt = 2 * w / (3 * np.sqrt(1 - a))
    wa = w * np.sqrt(a / (1 - a))
    assert max(sum(wt), sum(wa)) < 0.99
    return wt @ time, 4 / 3 + wa @ (angle - 2 * np.arccos(np.sqrt(a)))


def test_finite_separation():
    for lam in (0, 0.4):
        center = np.array([*survey(lam, 0), *survey(lam, 0.5)])
        # Allow .004 twice, plus the slow sampling residuals.
        widths = np.array([0.008, 0.008, 0.042, 0.04001])
        boxes = []
        for signs in product((-1, 1), repeat=4):
            m, j, mt, jt = center + widths * signs
            boxes.append(
                [
                    0.75
                    * ((4 + 2 * c) * j - 3 * (1 + c) * j * mt / (sqrt(2) * m) + c * jt)
                    for c in (sqrt(2) - 2, sqrt(2) - 1)
                ]
            )
        lo, hi = np.min(boxes, axis=0)[0], np.max(boxes, axis=0)[1]
        if lam == 0:
            assert 0.937 < lo < 1 < hi < 1.137
        else:
            assert 1.147 < lo < 1.22282 < hi < 1.363


def test_one_raw_direction():
    b = sqrt(A[2])
    first = cartesian(0, 0.5, b)
    second = cartesian(0.4, 0.5, b)
    assert min(np.subtract(first, second)) > 0.4408
