"""Geometric controls only. No angular-coordinate or clock change is a v4 datum."""

from math import exp, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

U, V = 1 / 4, 1 / 2


def q(r):
    return sqrt(1 - r**2)


def s(r):
    return sqrt(1 - 2 * r**2)


def profile(r):
    x = 8 * (r - 3 / 8)
    a = 1 - x**2
    if a <= 0:
        return 0.0, 0.0, 0.0
    f = exp(1 - 1 / a)
    d = -16 * x / a**2
    return f, f * d, f * (d**2 - 128 * (1 + 3 * x**2) / a**3)


def integral(fn, left=U, right=V):
    return quad(fn, left, right, epsabs=1e-12, epsrel=1e-10)[0]


def test_scalar_action_off_shell():
    # Static phi=1+r² on the blank, without imposing its equation of motion.
    def terms(r, t, coupling):
        b, d, dd = profile(r)
        f = exp(t * b)
        h = q(r) ** 2
        box = h * dd + (2 / r - 4 * r) * d
        curvature = (12 - 6 * t * box - 6 * h * (t * d) ** 2) / f**2
        field = (1 + r**2) / f
        grad = 2 * r / f - t * d * field
        return r**2 * f**4 * (h * (grad / f) ** 2 + coupling * curvature * field**2)

    for t in (-0.01, 0.01):
        conformal = integral(lambda r: terms(r, t, 1 / 6) - terms(r, 0, 1 / 6))
        minimal = integral(lambda r: terms(r, t, 0) - terms(r, 0, 0))
        assert abs(conformal) < 1e-12
        assert abs(minimal) > 1e-5


def test_spacing_volume_and_opposite_release_means():
    def metric(r, t):
        b, d, _ = profile(r)
        f = exp(t * b)
        return f * q(r), f / q(r), f * r, f * (1 + t * r * d)

    def volume(t, end=V):
        def density(r):
            _, length, area_radius, _ = metric(r, t)
            return 4 * pi * length * area_radius**2

        return integral(density, U, end)

    def clock_cube(r, t):
        return (metric(r, t)[0] / q(r)) ** 3

    def restoring_area(t):
        end = brentq(lambda x: volume(t, x) - volume(0), V - 0.01, V + 0.01)
        return 4 * pi * metric(end, t)[2] ** 2

    def pull(r, t):
        # Compare with the blank release at the same areal radius R.
        _, length, radius, dr = metric(r, t)
        dlog = t * profile(r)[1] - r / q(r) ** 2
        return radius**2 * (dr * dlog / length**2 + radius)

    eps = 1e-5
    for t in (-eps, eps):
        timed = integral(lambda r: 4 * pi * r**2 / q(r) * clock_cube(r, t))
        assert abs(timed - volume(t)) < 1e-11

    dv = (volume(eps) - volume(-eps)) / (2 * eps)
    da = (restoring_area(eps) - restoring_area(-eps)) / (2 * eps)
    assert abs(dv - 0.884858906) < 1e-8
    assert abs(da + 2 * q(V) / V * dv) < 1e-7

    def kernel(r):
        return integral(lambda y: 3 * y**2 * s(y) / q(y), r, V)

    def drive(r):
        return (pull(r, eps) - pull(r, -eps)) / (2 * eps)

    base = kernel(U)
    for sign, expected in ((1, 0.35249823), (-1, -0.62390327)):

        def weight(r, sign=sign):
            return (kernel(r) if sign > 0 else base - kernel(r)) / (r**2 * s(r) ** 3)

        raw = integral(lambda r: weight(r) * drive(r))
        np.testing.assert_allclose(4 * pi * raw, sign * dv, atol=1e-8, rtol=0)
        assert abs(raw / integral(weight) - expected) < 1e-7


def h(r):
    return 1 - r * r


def atom(r):
    return h(r) / (2 * s(r) ** 3)


def density(r):
    return r * (1 + r**2) / s(r) ** 5


def coefficient(r):
    return h(r) / (4 * r**2)


def score(metric, with_offset=True):
    # metric(y) gives lapse, radial length per dy, areal radius.
    # Normalize the lapse using Middle's own clock at fixed areal radius w.
    w = 3 / 8
    centre = brentq(lambda y: metric(y)[2] - w, U, V)
    a = metric(centre)[0] / q(w)

    def dx(y):
        lapse, length, _ = metric(y)
        return a * length / lapse

    def gate(y):
        lapse, _, radius = metric(y)
        return (lapse / (2 * a * radius)) ** 2

    def interior(y):
        # Change variables from the drawn address r to y on the accepted band.
        r = np.tanh(np.arctanh(w) + integral(dx, centre, y))
        assert 0.249 < r < 0.501
        k = 3 * h(r) / (1 + r**2) if with_offset else 0
        return density(r) * (k - gate(y) / coefficient(r)) * h(r) * dx(y)

    ends = atom(V) * gate(V) / coefficient(V) - atom(U) * gate(U) / coefficient(U)
    return ends + integral(interior)


def test_one_score_on_changed_cones():
    from .compact_current import WIDTHS, odd

    def trial(t, case):
        def metric(y):
            if case == "conformal":
                f = exp(t * profile(y)[0])
                return f * q(y), f / q(y), f * y
            if case == "vacuum":
                f = sqrt(h(y) - 2 * t / y)
                return f, 1 / f, y
            f = sqrt(h(y) - 2 * t * (1 + y**2) / y)
            return q(y) * exp(t * y), 1 / f, y

        return metric

    def slope(case, offset=True):
        eps = 1e-6
        return (score(trial(eps, case), offset) - score(trial(-eps, case), offset)) / (
            2 * eps
        )

    def exact(r):
        return -s(r) / r + 2 * r / s(r)

    unit = exact(V) - exact(U)
    assert abs(slope("vacuum") - unit) < 2e-8
    assert abs(slope("conformal")) < 2e-8
    general = integral(lambda y: (h(y) + 2 * (1 + y**2) / h(y)) / s(y) ** 3)
    assert abs(slope("independent") - general) < 2e-8
    assert abs(slope("vacuum", False) - unit) > 0.1
    for b, target in zip(WIDTHS, [11.38707, 22.77413], strict=True):
        energy = pi * integral(lambda r: odd(r, b) ** 2, 0, b)
        assert abs(energy * unit / 4 - target) < 6e-6
    norm = atom(U) + atom(V) + integral(density, 0.249, 0.501)
    assert norm < 1.953
    assert norm / coefficient(0.501) < 2.618
    assert atom(U) + atom(V) + integral(density) < 1.949
    assert 4 * (U * atom(U) + V * atom(V)) < 2.695
