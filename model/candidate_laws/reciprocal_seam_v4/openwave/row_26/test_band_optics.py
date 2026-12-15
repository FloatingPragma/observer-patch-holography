"""Static analytic controls for the two optical band moments."""

import cmath
from math import isclose, pi, sqrt

import sympy as sp
from scipy.integrate import quad


def q(r):
    return sqrt(1 - r**2)


def survey(m, n, r):
    # Differentiate the optical warp and the directly released geodesic
    # independently. No curvature relation between m and n is imposed.
    drive = sp.Symbol("drive")
    lapse = sp.sqrt(1 - r**2) * (1 + drive * n)
    f = 1 - r**2 - 2 * drive * m / r
    warp = r / lapse
    slope = lapse * sp.sqrt(f) * warp.diff(r)
    kt = (1 - slope**2) / warp**2
    kr = -lapse * sp.sqrt(f) * slope.diff(r) / warp

    def read(expr):
        return sp.lambdify(r, expr, "math")

    def change(expr):
        return read(expr.diff(drive).subs(drive, 0))

    return (
        read(n),
        change((kt - kr) / (6 * (1 - r**2))),
        change(4 * sp.pi * r**2 / sp.sqrt(f)),
        change(f * lapse.diff(r) / lapse),
    )


def band(u, v, probes):
    n, h, volume, _ = probes
    z = n(v) - n(u)
    shear = quad(lambda r: 6 * (q(u) - q(r)) * (q(r) - q(v)) * h(r) / r, u, v)[0]
    spatial = quad(
        lambda r: (q(u) + q(v) - 2 * q(r) ** 3) * volume(r) / (4 * pi * r**3), u, v
    )[0]
    return (q(u) * q(v) * z + shear + spatial) / (v - u)


def point(u, v, x, probes):
    # Returns just the part fixed by band data, omitting any local m(x).
    n, h, volume, _ = probes
    z = n(v) - n(u)

    def moment(r):
        weight = 1 / q(u if r < x else v)
        return 6 * (weight * q(r) - 1) * h(r) / r + weight * volume(r) / (4 * pi * r**3)

    e = (z + quad(moment, u, v, points=[x])[0]) / (1 / q(v) - 1 / q(u))
    return x**3 * e / q(x)


def landing(u, v, sine, probes):
    """Azimuth alone from an exact fixed launch on each metric."""
    n, _, volume, inward = probes
    b = sine * u / q(u)
    drive = 1e-17j
    impact = b * cmath.exp(-drive * n(u))

    def sweep(r):
        lapse = q(r) * cmath.exp(drive * n(r))
        mass = q(r) ** 3 * volume(r) / (4 * pi * r)
        f = q(r) ** 2 - 2 * drive * mass / r
        local = impact * lapse / r
        return (local / (r * cmath.sqrt(f * (1 - local**2)))).imag / drive.imag

    def c(r):
        return sqrt(1 - (b * q(r) / r) ** 2)

    def g(r):
        return (1 / (r * c(r)) - 1 / (v * c(v))) / (1 + b**2)

    def spatial(r):
        return (
            (2 * g(r) / q(r) ** 4 - 1 / (r**3 * q(r) ** 2 * c(r)))
            * q(r) ** 3
            * volume(r)
            / (4 * pi * r)
        )

    inferred = quad(sweep, u, v)[0] / b + quad(spatial, u, v)[0]
    direct = quad(lambda r: g(r) * inward(r) / q(r) ** 2, u, v)[0]
    assert isclose(inferred, direct, rel_tol=0, abs_tol=3e-11)


def small_impact(u, v, probes):
    """Check plane vs transverse spreading from the b and b³ sweep terms."""
    n, h, volume, _ = probes
    length = 1 / u - 1 / v
    cubic = (1 / u**3 - 1 / v**3) / 3 - length

    def p(r):
        return q(r) * volume(r) / (4 * pi * r**2)

    dl = quad(lambda r: (n(r) + p(r)) / r**2, u, v)[0]
    dk = quad(lambda r: q(r) ** 2 * (3 * n(r) + p(r)) / r**4, u, v)[0]
    observed = (
        dk / length
        + (length / 3 - cubic / length**2) * dl
        - sum((q(r) / r) ** 2 * n(r) for r in (u, v))
    )
    predicted = quad(lambda r: 6 * (r - u) * (v - r) * h(r) / (r**2 * (v - u)), u, v)[0]
    assert isclose(observed, predicted, rel_tol=0, abs_tol=2e-10)


def test_independent_profiles():
    r = sp.Symbol("r", positive=True)
    for m, n in (
        (1, -1 / (r * (1 - r**2))),
        (r * sp.sin(5 * r), sp.sin(7 * r) + 3),
        (0, 4),
    ):
        probes = survey(m, n, r)
        inward = probes[-1]
        for u, v in [(0.2, 0.25), (0.4, 0.5), (0.3, 0.82)]:
            for sine in [0.5, 1 / 3]:
                landing(u, v, sine, probes)
            small_impact(u, v, probes)
            direct = quad(inward, u, v)[0] / (v - u)
            assert isclose(band(u, v, probes), direct, rel_tol=0, abs_tol=2e-11)
            if m == 1:
                assert isclose(direct, 1 / (u * v), rel_tol=0, abs_tol=2e-11)
        x = sqrt(0.5)
        assert isclose(
            point(0.3, 0.82, x, probes), x * x * inward(x), rel_tol=0, abs_tol=2e-11
        )


def test_spatial_correction_matters():
    # Conformal perturbation at fixed areal coordinates. At x only the
    # slope survives. Omitting the local term predicts a different D.
    r = sp.Symbol("r", positive=True)
    w = r - sp.Rational(1, 2)
    m = -(r**3) * w - r**2 * (1 - r**2) * w.diff(r)
    probes = survey(m, w / (1 - r**2), r)
    x = 0.5
    assert abs(probes[1](x)) < 1e-12
    assert isclose(x * x * probes[-1](x), 1 / 8, abs_tol=1e-12)
    assert abs(point(0.3, 0.82, x, probes)) < 1e-12
