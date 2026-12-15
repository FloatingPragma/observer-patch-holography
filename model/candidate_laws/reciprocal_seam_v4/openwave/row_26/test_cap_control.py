"""Static cap controls. All changes are derivatives in a supplied spherical family."""

from math import asin, sqrt

import numpy as np
import sympy as sp
from scipy.integrate import quad

A, B, C = 1 / 4, 3 / 8, 1 / 2
MU = 0.01
PULSE = 0.02


def q(r):
    return sqrt(1 - r * r)


def x(r):
    return 1 / q(r)


def integrate(f, lo, hi):
    return quad(f, lo, hi, epsabs=2e-13, epsrel=1e-12)[0]


def moment(r):
    # Integral r dx at L=1
    return r * x(r) - asin(r)


def hat(r):
    z = A if r <= B else C
    return (moment(r) - moment(z)) / (moment(B) - moment(z))


MID = (x(A) + x(B)) / 2
HALF = (x(B) - x(A)) / 2
R0 = sqrt(1 - 1 / MID**2)


def pulse(r):
    """Hidden change in the enclosed mass and its derivative in areal radius."""
    if not A < r < B:
        return 0.0, 0.0
    s = (x(r) - MID) / HALF
    g = s * (1 - s * s) ** 3 * (39 * s**4 - 26 * s * s + 3) / 3
    gp = (1 - s * s) ** 2 * (-143 * s**6 + 143 * s**4 - 33 * s * s + 1)
    u = x(r) ** 2 - 1
    return PULSE * u * g, PULSE * (2 * x(r) * g + u * gp / HALF) * r * x(r) ** 3


def test_compact_zero_moments_and_static_comparisons():
    s = sp.symbols("s")
    p = s * (1 - s * s) ** 7
    g = sp.diff(p, s, 4) / 2520
    assert sp.diff(g, s).subs(s, 0) == 1
    for j in range(4):
        assert sp.integrate(g * s**j, (s, -1, 1)) == 0
    for r in (0.26, 0.3, 0.35):
        u = (x(r) - MID) / HALF
        f = pulse(r)
        assert abs(f[0] - PULSE * (x(r) ** 2 - 1) * float(g.subs(s, u))) < 1e-14
        assert abs(f[1] - (pulse(r + 1e-7)[0] - pulse(r - 1e-7)[0]) / 2e-7) < 1e-8
    for rim in (A, B, C):
        # Use G_nn itself and the proper volume element for the cap integral.
        assert pulse(rim) == (0, 0)
        z = integrate(lambda r: (q(r) - q(rim)) * pulse(r)[1] / q(r), A, min(B, rim))
        assert abs(z) < 1e-12
        for power in (3, 4):
            assert (
                abs(
                    integrate(
                        lambda r: pulse(r)[0] / (r * q(r) ** power), A, min(B, rim)
                    )
                )
                < 1e-12
            )
    # Differentiate the actual areal proper-release equation at the test relay.
    g0 = -MU / R0**2
    g1 = g0 + pulse(R0)[1] / R0 - pulse(R0)[0] / R0**2
    assert abs(g1 - g0 - PULSE * MID**3 * (MID**2 - 1) / HALF) < 1e-12
    np.testing.assert_allclose(
        (R0, g0, g1), (0.320681585, -0.097241569, 0.020244794), atol=6e-10, rtol=0
    )


def test_weighted_releases_and_unmeasured_clock():
    left = moment(B) - moment(A)
    right = moment(C) - moment(B)
    strength = (x(B) - x(A)) / left - (x(C) - x(B)) / right
    assert abs(strength - 0.88509791403) < 1e-10
    assert abs(integrate(hat, A, B) + integrate(hat, B, C) - 0.12346043422) < 1e-10
    for changed in (0, 1):

        def mass(r):
            return MU + changed * pulse(r)[0]

        def mass_prime(r):
            return changed * pulse(r)[1]

        for L in (1, 2):
            # Homothetic control: physical radii L*r and masses L*mass(r).
            # Ruler-relative lapse, zero or invisible at every sampled rim.
            for gain in (0, 0.125):

                def ratio(r):
                    return gain * (r - A) * (r - B) * (r - C)

                def ratio_prime(r):
                    return gain * (
                        (r - A) * (r - B) + (r - B) * (r - C) + (r - C) * (r - A)
                    )

                def lapse(r):
                    return -mass(r) / (r * q(r) ** 2) + ratio(r)

                def release(r):
                    return (
                        mass_prime(r) / r - mass(r) / r**2 - q(r) ** 2 * ratio_prime(r)
                    ) / L

                ans = 0.0
                corr = 0.0
                for lo, hi, norm in ((A, B, left), (B, C, -right)):
                    dy = L * integrate(lambda r: mass(r) * r * x(r) ** 3, lo, hi)
                    assert abs(dy - L * MU * (x(hi) - x(lo))) < 1e-12
                    ans += L * integrate(lambda r: hat(r) * release(r), lo, hi)
                    corr += integrate(
                        lambda r: (r**2 * x(r) / norm - 2 * r * hat(r)) * ratio(r),
                        lo,
                        hi,
                    )

                    # Arbitrary lapse identity, with a different clock zero.
                    def clock(r):
                        return lapse(r) + 0.057

                    actual = L**2 * integrate(lambda r: r * x(r) * release(r), lo, hi)
                    pred = -2 * dy - L * (
                        hi * q(hi) * clock(hi) - lo * q(lo) * clock(lo)
                    )
                    pred += L * integrate(
                        lambda r: (1 - 2 * r * r) * x(r) * clock(r), lo, hi
                    )
                    assert abs(actual - pred) < 1e-12
                assert abs(ans + MU * strength - corr) < 1e-12
                if gain:
                    assert abs(corr) > 1e-6
