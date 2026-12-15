"""Conditional tangent ray and clock forecast on three held area shells."""

import json
from math import acos, asin, log, pi, sqrt
from pathlib import Path

from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
A, M, B, L = 0.25, 0.375, 0.5, 1.0
K, ETA = 0.04, 1.0
MU = K / (4 * ETA)
DIAL, ERROR = 0.01, 1e-8
SCALE = 10**12
CHANNELS = ("azimuth", "log_outer_to_inner_interval", "incidence", "bend")


def reading(y, lam):
    """Background values and slopes per z=t μ/a. lam=(a/L)^2."""
    if not 0 <= lam < y**2 < 1 or y <= 0:
        raise ValueError("Require 0 < a < b < L")
    fa, fb = 1 - lam, 1 - lam / y**2
    phi, beta = acos(y), asin(y * sqrt(fb / fa))
    dphi = (2 + y) * sqrt((1 - y) / (1 + y))
    dq = 1 / fa - y / fb
    dbeta = sqrt((y**2 - lam) / (1 - y**2)) * dq
    return (
        (phi, log(fb / fa) / 2, beta, phi + beta - pi / 2),
        (dphi, dq, dbeta, dphi + dbeta),
    )


def blind(y):
    """Roots in lam for a blind clock, then a blind local bend."""
    p = 1 + y + y**2
    lo, hi = 0.0, y
    for _ in range(64):
        w = (lo + hi) / 2
        if (2 + y) * w * (w**2 + 1 - y**2) + p * w**2 < y**3 * (1 + y):
            lo = w
        else:
            hi = w
    return y**2 / p, y**2 - w**2


def slip(x0, lam):
    """Extra azimuth per z. Use x=1−s² to remove the turning singularity."""
    width = 1 - x0

    def integrand(s):
        x = 1 - s * s
        u = 1 - s * s / width
        shape = (4 * u * s**2 / width) ** 3 * (2 * u - 1)
        return 2 * (x**2 - lam) * shape / (s**2 * (1 + x) ** 1.5)

    d = quad(integrand, 0, sqrt(width), epsabs=1e-13, epsrel=1e-13)[0]
    derivative = (
        2 * x0 / (1 - x0**2) ** 1.5 + 3 * x0 * (x0**2 - lam) / (1 - x0**2) ** 2.5
    )
    return (1 - lam) * d, (1 - lam) * width**2 * derivative * 8 / 315


def bounds(y, lam, scale, h, error):
    """Central differences for the exact nominal test family, per unit t."""
    d = h * abs(scale)
    fa, fb = 1 - lam - 2 * d, 1 - lam / y**2 - 2 * d * y
    if min(fa, fb, 1 - 3 * d, h) <= 0:
        raise ValueError(
            "The two trials must be static and outside the turning barrier"
        )
    x, w = 1 / fa, y / fb
    t = sqrt((y**2 - lam + 2 * d * y**3) / (1 - y**2 - 2 * d * (1 - y**3)))
    phi = 15 * acos(y) * 1.5**3 / (1 - 3 * d) ** 3.5
    q1, q2, q3 = x + w, 2 * (x**2 + w**2), 8 * (x**3 + w**3)
    beta = t * (q3 + (1 + t**2) * (3 * q1 * q2 + (1 + 3 * t**2) * q1**3))
    f = abs(scale) ** 3 * h**2 / 6
    return tuple(
        n * error / h + f * b
        for n, b in zip((1, 1, 1, 2), (phi, q3, beta, phi + beta), strict=True)
    )


def receipt():
    y, lam, scale = A / B, (A / L) ** 2, MU / A
    base, slopes = reading(y, lam)
    shift, floor = slip(A / M, lam)

    def packed(xs):
        return [round(z * SCALE) for z in xs]

    return {
        "kind": "conditional static metric, no measured rays",
        "a_middle_b_L": [A, M, B, L],
        "K_eta_mu": [K, ETA, MU],
        "channels": CHANNELS,
        "scale": SCALE,
        "reference": packed(base),
        "per_dial": packed([scale * d for d in slopes]),
        "slip_extra_per_dial": packed([scale * shift, 0, 0, scale * shift]),
        "slip_lower_per_dial": round(scale * floor * SCALE),
        "blind_lambda_clock_bend": packed(blind(y)),
        "dial_half_step": DIAL,
        "absolute_error_per_angle_or_log_ratio": ERROR,
        "nominal_slope_error": packed(bounds(y, lam, scale, DIAL, ERROR)),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
