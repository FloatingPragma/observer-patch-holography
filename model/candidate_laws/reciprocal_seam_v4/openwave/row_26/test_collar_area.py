"""A smooth interior change with zero optical, clock-mean and spatial residuals."""

import math

import pytest
import sympy as sp
from scipy.integrate import quad


@pytest.mark.parametrize("rest,moving", [(1, 0), (0, 1)])
def test_fixed_clock_means_allow_independent_local_signs(rest, moving):
    # Work on the inner band only. psi = f'/W with prescribed central jet.
    r = sp.Symbol("r")
    centre = sp.Rational(5, 16)
    y = r - centre
    x = 32 * y
    q2 = 1 - r**2
    p = 1 / (q2 * (1 + 10 * r * q2))
    weight = (p + 1 / q2) / q2
    a = sp.Rational(25 * rest - 16 * moving, 54)
    b = (rest - 6 * a) / (2 * q2.subs(r, centre))
    w, dw, ddw = (weight.diff(r, k).subs(r, centre) for k in range(3))
    f = (a * w * y + a * dw * y**2 / 2 + (a * ddw + b * w) * y**3 / 6) * sp.exp(
        -(x**4) / (1 - x**2)
    )
    psi = f.diff(r) / weight
    # Independent pullback of N and F by restoring areal radius.
    t = sp.Symbol("t")
    old = r * sp.exp(-t * psi)
    n = psi + (1 - old**2).diff(t).subs(t, 0) / (2 * q2)
    field = (1 - old**2) * sp.exp(-2 * t * psi) / old.diff(r) ** 2
    mass = -r * field.diff(t).subs(t, 0) / 2
    release = r**2 * q2 * n.diff(r) + 2 * r**2 * mass / q2
    b0 = -2 * mass.diff(r) / r**2
    bu = (25 * b0 - 18 * (release - mass) / r**3) / 16
    assert b0.subs(r, centre) == rest
    assert bu.subs(r, centre) == moving
    assert release.subs(r, centre) == 2 * centre**3 * a != 0

    # Integrate each raw clock numerator separately on the bump's open support.
    c = 1 / (r * q2)
    for reading in (
        mass / (r**2 * sp.sqrt(q2) ** 3),
        (c * mass - n) / q2,
        (p + 1 / q2) * n,
    ):
        integrand = sp.lambdify(r, reading, "math", cse=True)
        value, err = quad(integrand, 9 / 32, 11 / 32, epsabs=1e-11)
        assert math.isclose(value, 0, abs_tol=1e-9) and err < 1e-9
