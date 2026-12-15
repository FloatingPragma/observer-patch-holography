"""Check the short series by shooting null rays between equal-radius homes."""

from math import sin, sqrt

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def fraction(s, k, h, radial_change):
    """At the reflection set T=a=0. Shoot to a=0 at T=s on the return.

    The conformally stripped metric is -dT²+c² da²+f² dθ², even in T.
    At a=0 both the optical and proper radii are one.
    """

    def ray(start):
        def rhs(t, y):
            a, _, w, z = y
            f = 1 + a * (k + a * (h / 2 + 0.3 * a))
            df = k + a * (h + 0.9 * a)
            c = 1 + radial_change * t**2
            dc = 2 * radial_change * t
            # Non-affine T adds c dc (da/dT)² times each spatial velocity.
            correction = c * dc * w * w
            return [
                w,
                z,
                f * df * z * z / c**2 + (correction - 2 * dc / c) * w,
                (correction - 2 * df * w / f) * z,
            ]

        result = solve_ivp(
            rhs,
            (0, s),
            [0, 0, start, sqrt(1 - start**2)],
            method="DOP853",
            rtol=3e-13,
            atol=3e-15,
        )
        assert result.success
        return result.y[:, -1]

    tilt = brentq(lambda angle: ray(angle)[0], -0.5, 0.5, xtol=1e-14)
    a, theta, w, z = ray(tilt)
    assert abs(a) < 1e-12
    assert ((1 + radial_change * s * s) * w) ** 2 + z * z == pytest.approx(1, abs=1e-11)
    return sin(theta / 2) ** 2


@pytest.mark.parametrize(
    ("k", "h"), [(1.0, 0.0), (0.75, -1.0), (1.5, 0.4), (-0.8, 1.2)]
)
@pytest.mark.parametrize("radial_change", [0.0, 0.2, -0.2])
def test_coefficients(k, h, radial_change):
    lengths = np.array([0.05, 0.075, 0.10, 0.125, 0.15])
    fractions = np.array([fraction(float(s), k, h, radial_change) for s in lengths])
    # Extrapolate the even series after removing only its universal first term.
    powers = lengths**2
    response = (fractions - powers / 4) / powers**2
    coeff = np.polynomial.polynomial.polyfit(powers, response, 4)
    p = k * k
    assert 48 * coeff[0] == pytest.approx(p - 1, abs=2e-9)
    static = 4 * p * p - 5 * p + 1 - 3 * p * h
    assert 1440 * coeff[1] == pytest.approx(static - 24 * radial_change * p, abs=4e-6)
