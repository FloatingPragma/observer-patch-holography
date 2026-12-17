"""Test the polar identities from the Cauchy jet, independent of a PDE evolution."""

from fractions import Fraction as Q

import numpy as np
import sympy as sy

from . import pole as p


def test_scalar_hessian_and_polar_decoder():
    # Independent differentiation in stereographic coordinates based at the pole.
    y = sy.Matrix(sy.symbols("y:3"))
    z = y.dot(sy.Matrix(p.RAY))
    scale = 1 / (1 + y.dot(y) / 4)
    s = 2 * scale - 1
    zero = dict.fromkeys(y, 0)
    for w in [Q(1), Q(6, 5), Q(100, 101)]:
        for x in [Q(-1, 21), Q(1, 53)]:
            field = x * s * (z * scale) ** 2
            # A nonconstant w with arbitrary first derivative is allowed.
            psi = w + y[0] - 4 * y[1]
            pi = 2 * x * s * z * scale / psi**6
            S = sy.hessian(field, y).subs(zero) / w**4
            M = sy.Matrix([pi.diff(t).subs(zero) / w**2 for t in y])
            tensor = sy.Matrix([[sy.trace(S), *M]]).col_join(M.row_join(S)) / 2
            truth = tuple(tensor[i, j] for i, j in p.panel.interval.MONOMIALS)
            v = [p.reading(f.normal, x, w) for f in p.panel.settings()]
            matrix, last = p.recover(v)
            assert matrix == truth
            assert v[-1] == last
            checks = p.compare(v, x)
            assert checks["independent_gain_residual"] == 0
            assert not any(checks["axis_residuals"])
            assert checks["null_residual"] == x * x / w**8 * (1 - 1 / w**8)
            assert (
                p.compare([v[0], v[1] + 1, *v[2:]], x)["independent_gain_residual"] != 0
            )
            assert p.compare(v, 2 * x)["independent_gain_residual"] != 0


def test_alternative_and_constraints():
    assert p.coefficients() == {
        "scale_quadratic": Q(2, 1575),
        "central_cubic": -Q(8, 1575),
        "momentum_cubic": -Q(16, 1575),
        "null_quartic": Q(16, 1575),
    }
    w, x = Q(7, 6), Q(1, 300)
    corrected = [p.reading(f.normal, x, w, corrected=True) for f in p.panel.settings()]
    check = p.compare(corrected, x)
    assert check["null_residual"] == 0
    assert check["independent_gain_residual"] != 0
    assert not any(check["axis_residuals"])


def test_areal_emitter_clock_in_flat_flrw():
    # a(t)=t**b, u=1. Find reception time from comoving light travel
    # and keep proper radius fixed on the neighbouring cone.
    for b in (0.5, 1.0, 1.7, 2.0):

        def h(t, b=b):
            z = (t ** (1 - b) - 1) / (1 - b) if b != 1 else sy.log(t)
            r = t**b * z
            dt_du = t**b / (1 + b * r / t)
            clock2 = (1 - (b * r / t) ** 2) * dt_du**2
            return float(3 * ((clock2 - 1) / r**2 + 1))

        approx = np.array([h(1 + dt) for dt in (2e-4, 1e-4)])
        assert abs(2 * approx[1] - approx[0] - (3 - 3 * b * (b - 1))) < 2e-6


def test_area_and_volume_coefficients():
    # Constant intrinsic curvature 4 and 1 at the same fixed small ball volume.
    # Use exact radial formulas and revert the volume series to required order.
    l = sy.symbols("l")

    def ball(k):
        r = l + sy.Rational(k**2, 15) * l**3
        area = 4 * sy.pi * (sy.sin(k * r) / k) ** 2
        volume = 2 * sy.pi / k**2 * (r - sy.sin(2 * k * r) / (2 * k))
        return sy.series(area, l, 0, 5).removeO(), sy.series(volume, l, 0, 7).removeO()

    a, v = ball(2)
    a0, v0 = ball(1)
    assert sy.expand(v - v0) == 0
    assert sy.expand(-15 * (a - a0) / (4 * sy.pi * l**4)) == 3 * (4 - 1)


def test_strict_separation_at_stated_drive():
    lo, hi = p.rigorous_bound()
    assert Q(802, 10**16) < lo < hi < Q(833, 10**16)
