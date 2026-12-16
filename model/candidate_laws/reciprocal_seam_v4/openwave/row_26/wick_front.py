"""Four fixed readings of the regular planar transverse Wick-square response."""

from fractions import Fraction as Q
import json
from math import comb, factorial, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.interpolate import BSpline
from scipy.special import roots_legendre

OUT = Path(__file__).with_suffix(".json")
OFFSETS = (-2, -1, 1, 2)
BOX = BSpline.basis_element(np.arange(-6, 7))


def c(x, n=0):
    """Unit-width twelve-box convolution, nth derivative at a rational offset."""
    j = 11 - n
    return sum(
        (-1) ** k * comb(12, k) * max(Q(x) + 6 - k, 0) ** j for k in range(13)
    ) / factorial(j)


A, B = c(1, 1), c(2, 1)
DET = A * c(2, 3) - B * c(1, 3)
WEIGHTS = tuple(q / (2 * DET) for q in (A, -B, B, -A))


def blank(r, h, delay=0):
    """K divided by pi/8. Appointment times stay fixed under a delay."""
    return tuple(
        sum(
            coeff * c(x - delay / h, n) / (h ** (n + 1) * r ** (5 - n))
            for n, coeff in enumerate((3, 3, 1))
        )
        for x in OFFSETS
    )


def decode(values, r, h):
    """Use slopes in units of pi/8 after removing the blank gain."""
    return r**3 * h**4 * sum(a * y for a, y in zip(WEIGHTS, values, strict=True))


def coherent(r, h, order=16):
    """Raw change per power for a unit coherent derivative at both windows."""
    # -2 Im (r^2-(T-i0)^2)^(-3/2) is -1/r times the r derivative
    # of 2 theta(T-r)/sqrt(T^2-r^2). Put T-r=h*y^2 before differentiating
    # the translated smoothing kernel. The Wick cross term contributes 2.
    r, h = float(r), float(h)
    nodes, weights = roots_legendre(order)
    readings = []
    for x in OFFSETS:
        edges = np.sqrt(np.arange(x + 7))
        half = np.diff(edges)[:, None] / 2
        y = edges[:-1, None] + half * (nodes + 1)
        z = x - y**2
        d = 2 * r + h * y**2
        f = (BOX(z, 1) + h * BOX(z) / d) / np.sqrt(d)
        readings.append(float(8 * (half * weights * f).sum() / (r * h**1.5)))
    return readings


def panel(r, h):
    main = blank(r, h)
    derivative = []
    width = []
    for x in OFFSETS:
        coeff = [p / (h ** (n + 1) * r ** (5 - n)) for n, p in enumerate((3, 3, 1))]
        derivative.append(-sum(a * c(x, n + 1) / h for n, a in enumerate(coeff)))
        # A fractional width change at fixed appointments, with constant gain.
        width.append(
            -sum(a * ((n + 1) * c(x, n) + x * c(x, n + 1)) for n, a in enumerate(coeff))
        )
    error_gain = float(r**3 * h**4 * sum(map(abs, WEIGHTS))) * 8 / pi
    raw = coherent(r, h)
    shift = decode([v * 8 / pi for v in raw], float(r), float(h))
    return dict(
        range=float(r),
        width=float(h),
        blank=[pi * float(v) / 8 for v in main],
        delay_slope=float(decode(derivative, r, h)),
        gain_slope=float(decode(main, r, h)),
        fractional_width_slope=float(decode(width, r, h)),
        unit_error_gain=error_gain,
        coherent_samples=raw,
        apparent_delay=shift,
        scaled_delay=shift / (float(h) ** 2 * sqrt(float(h))),
    )


def report():
    return dict(
        scope="Regular planar limit at fixed times R + offset*h. Unit gain, supplied alignment.",
        offsets=OFFSETS,
        first=[str(A), str(B)],
        third=[str(c(i, 3)) for i in (1, 2)],
        determinant=str(DET),
        weights_before_8R3h4_over_pi=list(map(str, WEIGHTS)),
        panels=[panel(r, Q(1, k)) for r in (Q(13, 4), Q(4)) for k in (8, 16, 32)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
