"""Enclose all positive phases of the two native matchings and the clock response."""

from fractions import Fraction as F
from math import asin, factorial, inf, nextafter

import mpmath as mp
import numpy as np


ANGLE = F(1, 8)
CLOCK = 2048
PHASE_RADIUS = 5e-12


def series(x, odd):
    start = int(odd)
    return sum(
        (-1) ** j * x ** (2 * j + start) / factorial(2 * j + start) for j in range(9)
    )


def matching(size, first, sine, cosine):
    rows = [{i: F(1)} for i in range(size)]
    for i in range(first, size - 1, 2):
        rows[i] = {i: cosine, i + 1: sine}
        rows[i + 1] = {i: -sine, i + 1: cosine}
    return rows


def phase_enclosures(n):
    """One rational residual certificate per eigenvalue of (Rᵀ−R)/(2i)."""
    size = 2 * n
    # At 1/8 the first omitted terms in both alternating series are < 1e-30.
    scale = 2**60
    sine, cosine = (
        F(round(series(ANGLE, odd) * scale), scale) for odd in (True, False)
    )
    intra = matching(size, 0, -sine, cosine)
    inter = matching(size, 1, sine, cosine)
    rotation = []
    for row in inter:
        result = {}
        for middle, x in row.items():
            for j, y in intra[middle].items():
                result[j] = result.get(j, 0) + x * y
        rotation.append(result)
    # H = i S. S is real and antisymmetric. Rotation coefficients are dyadic.
    skew = [dict() for _ in range(size)]
    for i, row in enumerate(rotation):
        for j, value in row.items():
            skew[i][j] = skew[i].get(j, 0) + value / 2
            skew[j][i] = skew[j].get(i, 0) - value / 2
    approx = np.zeros((size, size), complex)
    for i, row in enumerate(skew):
        for j, value in row.items():
            approx[i, j] = 1j * float(value)
    values, vectors = np.linalg.eigh(approx)
    max_error = F(0)
    for lam, vector in zip(values, vectors.T, strict=True):
        real = list(map(F, vector.real.tolist()))
        imag = list(map(F, vector.imag.tolist()))
        if sum(x * x + y * y for x, y in zip(real, imag, strict=True)) <= F(1, 4):
            raise ValueError("Null approximate mode")
        value = F(float(lam))
        for i, row in enumerate(skew):
            x = -sum(c * imag[j] for j, c in row.items()) - value * real[i]
            y = sum(c * real[j] for j, c in row.items()) - value * imag[i]
            max_error = max(max_error, abs(x) + abs(y))
    # Matrix 2-norm rounding per rotation layer ≤ 2/2^60. The product, and
    # hence H, differ by < 8/2^60. Use d ≥ sqrt(d) and ||v|| > 1/2.
    eigen_error = 2 * size * max_error + F(8, scale)
    if eigen_error >= F(2, 10**12) or np.min(np.diff(values)) < 1e-8:
        raise ValueError("Residual disks do not isolate the full Hermitian spectrum")
    # ||R-I|| ≤ 4 sin(1/16) < 1/4 places every phase on the principal branch.
    # Check the proposed arcsine centers by rational substitution; cos(phi) > .96.
    phases = [asin(x) for x in values if x > 0]
    if len(phases) != n or max(phases) >= 0.26 or min(phases) <= PHASE_RADIUS:
        raise ValueError("Missing or aliased positive phase")
    for p, lam in zip(phases, values[-n:], strict=True):
        if abs(series(F(p), True) - F(float(lam))) > F(1, 10**15):
            raise ValueError("Failed trigonometric phase enclosure")
    return phases, float(eigen_error)


def clock_magnitude(theta, phase):
    iv = mp.iv
    delta = (theta - iv.mpf([phase - PHASE_RADIUS, phase + PHASE_RADIUS])) / 2
    den = iv.sin(delta)
    if den.a <= 0 <= den.b:
        return [0.0, 1.0]
    mag = (iv.sin(CLOCK * delta) / (CLOCK * den)) ** 4
    return [
        max(0.0, nextafter(float(mag.a), -inf)),
        min(1.0, nextafter(float(mag.b), inf)),
    ]


def calibrate(n, parent_interval):
    mp.iv.dps = 45
    phases, residual = phase_enclosures(n)
    threshold = [p / 10 for p in parent_interval]
    if (
        not phases[0] + PHASE_RADIUS
        < threshold[0]
        < threshold[1]
        < phases[1] - PHASE_RADIUS
    ):
        raise ValueError("The parent clock does not isolate exactly one light phase")
    rows = []
    for j in range(1, CLOCK // 2):
        theta = 2 * mp.iv.pi * j / CLOCK
        if theta.a >= threshold[1]:
            break
        if theta.b >= threshold[0]:
            raise ValueError("A clock bin straddles the uncertain parent cutoff")
        response = [clock_magnitude(theta, p) for p in phases]
        # The physical terminal Majorana has sum of squared one-mode weights 1.
        # A maximum over all bright modes therefore bounds their combined row norm.
        rows.append(
            {
                "bin": j,
                "light_response": response[0],
                "bright_response_upper": max(r[1] for r in response[1:]),
            }
        )
    return {
        "positive_phase_centers": phases,
        "phase_radius": PHASE_RADIUS,
        "hermitian_eigenvalue_residual_bound": residual,
        "independent_phase_cutoff_interval": threshold,
        "bins": rows,
    }
