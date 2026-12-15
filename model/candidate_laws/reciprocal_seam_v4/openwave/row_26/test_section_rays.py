"""Independent connection and geodesic checks on a moving spherical annulus."""

from functools import cache

import sympy as sp


def test_perpendicular_screen_and_tangent_bend():
    # Use a meridian as ray plane, so phi is the perpendicular screen and
    # theta is the in-plane angle Phi. Work at fixed r in the untrapped band.
    coords = t, r, theta, phi = sp.symbols("t r theta phi", real=True)
    z, drive = sp.symbols("z drive", real=True)
    n, m = (sp.Function(name)(t, r) for name in ("n", "m"))
    q2 = 1 - r**2
    lapse = sp.sqrt(q2) * (1 + drive * n)
    f = q2 - 2 * drive * m / r
    metric = sp.diag(-(lapse**2), 1 / f, r**2, r**2 * sp.sin(theta) ** 2)

    @cache
    def gamma(i, j, k):
        return (
            metric[i, j].diff(coords[k])
            + metric[i, k].diff(coords[j])
            - metric[j, k].diff(coords[i])
        ) / (2 * metric[i, i])

    def screen(i, j):
        # R^phi_{i phi j} already includes the unit screen normalization.
        return (
            gamma(3, j, i).diff(phi)
            - gamma(3, 3, i).diff(coords[j])
            + sum(
                gamma(3, 3, b) * gamma(b, j, i) - gamma(3, j, b) * gamma(b, 3, i)
                for b in range(4)
            )
        ).subs(theta, sp.pi / 2)

    def delta(expr):
        return sp.diff(expr, drive).subs(drive, 0)

    # Null and unit frequency at the event. Use both signs of z.
    k = (1 / lapse, z * sp.sqrt(f), sp.sqrt(1 - z**2) / r)

    def contract(form):
        return sum(k[i] * k[j] * form(i, j) for i in range(3) for j in range(3))

    j_full = contract(screen)
    assert sp.simplify(j_full.subs(drive, 0)) == 0
    # First acceleration of an initially static timelike geodesic.
    d = delta(r**2 * gamma(1, 0, 0) / lapse**2)
    expected = (
        (d + 2 * m) / r**3
        + 2 * z * m.diff(t) / (q2 * r**2)
        + z**2 * (m.diff(r) / r**2 - 3 * m / r**3)
    )
    assert sp.simplify(delta(j_full) - expected) == 0

    # At the tangent dr/dell=0, so d²r/dPhi²=(d²r/dell²)/(dPhi/dell)².
    rdd = -contract(lambda i, j: gamma(1, i, j)).subs(z, 0)
    bend = rdd / k[2].subs(z, 0) ** 2
    assert sp.simplify(bend.subs(drive, 0) - r) == 0
    assert sp.simplify(delta(bend) + r**3 * delta(j_full.subs(z, 0))) == 0

    # Differentiate ln(omega)=ln(N dt/dell) along the null geodesic.
    # Normalize the tangent only at launch. Its t velocity varies en route.
    vt, vr = sp.symbols("vt vr")
    velocity = (vt, vr, 1 / r)
    tdd = -sum(
        gamma(0, i, j) * velocity[i] * velocity[j] for i in range(3) for j in range(3)
    )
    rate = (vt * lapse.diff(t) + vr * lapse.diff(r)) / lapse + tdd / vt
    assert sp.simplify(rate.subs(vr, 0)) == 0
    # The rate has no angular velocity dependence here, since
    # Gamma^t_{theta theta}=0. At vr=0 only the vr derivative survives.
    assert gamma(0, 2, 2) == 0
    w = rdd * rate.diff(vr).subs({vt: 1 / lapse, vr: 0})
    assert sp.simplify(w.subs(drive, 0) - 1 / q2) == 0
    j_tangent = j_full.subs(z, 0)
    assert sp.simplify(d - r**7 * delta(j_tangent) + r**3 * q2**2 * delta(w)) == 0
