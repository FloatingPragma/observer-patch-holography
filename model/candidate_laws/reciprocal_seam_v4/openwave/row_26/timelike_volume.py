"""Volume certificate from two crossing families. Synthetic spherical controls."""

from itertools import product
import json
from math import isfinite, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.optimize import brentq

OUT = Path(__file__).with_suffix(".json")
U = sqrt(0.5)
B = sqrt(2)


def shape(m, j, mt, jt):
    """M,J for light then M,J at 1/sqrt(2). No assumed lapse profile."""
    if not all(isfinite(x) and x > 0 for x in (m, j, mt, jt)):
        raise ValueError("positive finite time and angle means required")
    a, b = U * mt / m, jt / j
    if a > B + 1e-12 or b + 1e-12 < a**3 or b > 2 * a + 1e-12:
        raise ValueError("incompatible moments")
    gap = b - 3 * a + 2
    lo, hi = [0.75 * j * (4 - 3 * a + c * gap) for c in (B - 2, B - 1)]
    return dict(radius=m / j, mean=a, third=b, width_factor=gap, shape=[lo, hi])


def error_box(m, j, mt, jt, eps):
    """Outward budget for relative error eps per input, including quadrature."""
    if not 0 <= eps < 1 or not all(isfinite(x) and x > 0 for x in (m, j, mt, jt)):
        raise ValueError("positive means and a relative bound below one required")

    # Multi-affine in 1/M, J, Mt and Jt. The extrema occur at corners.
    def extremum(c, choose):
        return choose(
            0.75 * ((4 + 2 * c) * y - 3 * (1 + c) * y * U * s / x + c * t)
            for e in product((1 - eps, 1 + eps), repeat=4)
            for x, y, s, t in [np.array([m, j, mt, jt]) * e]
        )

    return [extremum(B - 2, min), extremum(B - 1, max)]


def controls(lam, q):
    if not 0 <= lam <= 0.4 or q not in (0, 1 / 3, 0.5):
        raise ValueError("outside tested controls")
    return sqrt(1 - q), Polynomial([1, 0, lam, 0, -lam])


def moments(lam, q):
    """Independent variable x is optical radius in rim units in these controls."""
    u, lapse = controls(lam, q)

    def mean(n):
        return (
            4
            * quad(
                lambda x: x**2 * ((1 - q * lapse(x) ** 2) / (1 - q)) ** (n / 2),
                0,
                1,
                epsabs=5e-14,
                epsrel=5e-14,
            )[0]
        )

    return mean(1) / u, mean(3)


def chord(lam, q, b):
    """Time and swept angle of one chord via the regularized turning integral."""
    if not 0 < b < 1:
        raise ValueError("take an interior launch sine")
    u, lapse = controls(lam, q)
    y2 = Polynomial([0, 0, 1]) * (1 - q * lapse**2) / (1 - q)
    x0 = brentq(lambda x: y2(x) - b * b, 0, 1, xtol=1e-15)
    div, _ = divmod(y2, Polynomial([-x0, 1]))

    def integrand(t, time):
        x = x0 + (1 - x0) * t * t
        # y²-b²=(x−x0) div(x). This removes the turn singularity.
        return 4 * sqrt((1 - x0) / div(x)) * (x / u if time else b / x)

    return tuple(
        quad(integrand, 0, 1, args=(time,), epsabs=2e-13, epsrel=2e-13)[0]
        for time in (True, False)
    )


def directions(j, jt, js):
    """Shape using only swept angles, at speeds 1, sqrt(1/2), sqrt(2/3)."""
    if not all(isfinite(x) and x > 0 for x in (j, jt, js)):
        raise ValueError("positive bearing means required")
    d = (j + jt) / 2 - js
    if d < -1e-12 or jt > 2 * B * j + 1e-12:
        raise ValueError("inconsistent bearing means")
    low = 4 * B
    high = (2 * B - 2) / (0.5 + B - (1.5) ** 1.5)
    return [0.75 * (2 * j - jt + k * d) for k in (low, high)]


def read():
    out = []
    for lam in (0, 0.4):
        m, j = moments(lam, 0)
        mt, jt = moments(lam, 0.5)
        _, n = controls(lam, 0.5)
        _, js = moments(lam, 1 / 3)
        truth = 3 * (Polynomial([0, 0, 1]) * n**3).integ()(1)
        out.append(
            dict(
                lam=lam,
                null=[m, j],
                slower=[mt, jt],
                third_angle=js,
                angles_only=directions(j, jt, js),
                inferred=shape(m, j, mt, jt),
                one_percent=error_box(m, j, mt, jt, 0.01),
                direct_shape=truth,
                light_chord=chord(lam, 0, 0.6),
                slower_chord=chord(lam, 0.5, 0.6),
            )
        )
    return dict(synthetic_controls=out, held_sine=0.6, measured_v4_geometry=None)


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
