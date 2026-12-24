"""Exact scalar curvature of the three-parameter labelled sign experiment."""

from fractions import Fraction as F
from itertools import product
from math import atanh, pi


def multiply(x, y):
    return [
        sum(x[i] * y[k - i] for i in range(k + 1)) for k in range(min(len(x), len(y)))
    ]


def quotient(x, y):
    """Divide Taylor series at a regular point, including the constant term."""
    result = []
    for k in range(min(len(x), len(y))):
        result.append(
            (x[k] - sum(result[k - i] * y[i] for i in range(1, k + 1))) / y[0]
        )
    return result


def slope(x):
    return [k * x[k] for k in range(1, len(x))]


def curvature(h, z):
    """Return scalar curvature, first and second z derivatives, and diagonal metric."""
    h, z = F(h), F(z)
    law = ((F(1), h), (F(1, 5), 1 - h))
    A, C = [F(0)] * 4, [F(0)] * 4
    for (i, p), (j, q) in product(law, repeat=2):
        # i,j are squared reliabilities. Variable is delta z.
        den = [1 - i * j * z * z, -2 * i * j * z, -i * j, 0]
        w = quotient([p * q * i, 0, 0, 0], den)
        for k, u in enumerate(w):
            A[k] += u
            C[k] += j * u
    cross = multiply([z, 1, 0, 0], C)
    low = [x - y for x, y in zip(A, cross, strict=True)]
    high = [x + y for x, y in zip(A, cross, strict=True)]
    alpha, beta, gamma = (quotient(slope(d), d) for d in (low, high, C))
    num = [
        a + b - c - d - e
        for a, b, c, d, e in zip(
            multiply(alpha, alpha),
            multiply(beta, beta),
            multiply(alpha, beta),
            multiply(alpha, gamma),
            multiply(beta, gamma),
            strict=True,
        )
    ]
    r, dr, half = quotient(num, [2 * c for c in C])
    return r, dr, 2 * half, (low[0], high[0], C[0])


def test_calibration(h, z):
    r, dr, ddr, metric = curvature(h, z)
    ds = atanh(float(z))
    assert dr != 0
    gain = -ds / float(dr)
    return dict(
        h=str(h),
        z=str(z),
        scalar=float(r),
        minus_dR_dz=float(-dr),
        exact_minus_dR_dz=str(-dr),
        second=float(ddr),
        metric=[str(x) for x in metric],
        score_slope=ds,
        area_coefficient=2 * pi / 15 * float(dr),
        gain_for_negative_scalar=gain,
        objective_second=-1 / float(1 - z * z) - gain * float(ddr),
    )
