"""Static spherical response at fixed areal radius, derived from optical ranges."""

from functools import cache

import sympy as sp


def test_sectional_curvatures_with_arbitrary_spatial_response():
    # Any smooth m and log-lapse n in an open annulus 0 < r < 1.
    coords = r, theta, _phi = sp.symbols("r theta phi", real=True)
    drive, target = sp.symbols("drive M", real=True)
    m, n = (sp.Function(name)(r) for name in ("m", "n"))
    q = sp.sqrt(1 - r**2)
    lapse = q * (1 + drive * n)
    f = q**2 - 2 * drive * m / r
    optical = sp.diag(1 / f, r**2, r**2 * sp.sin(theta) ** 2) / lapse**2

    @cache
    def gamma(i, j, k):
        return (
            optical[i, j].diff(coords[k])
            + optical[i, k].diff(coords[j])
            - optical[j, k].diff(coords[i])
        ) / (2 * optical[i, i])

    def sectional(i, j):
        # R^i_{j i j}/g_jj on coordinate planes. Unit sphere is positive.
        curvature = (
            gamma(i, j, j).diff(coords[i])
            - gamma(i, i, j).diff(coords[j])
            + sum(
                gamma(i, i, k) * gamma(k, j, j) - gamma(i, j, k) * gamma(k, i, j)
                for k in range(3)
            )
        )
        return (curvature / optical[j, j]).subs(theta, sp.pi / 2)

    def delta(expr):
        return sp.factor(expr.diff(drive).subs(drive, 0))

    tangential, radial = sectional(1, 2), sectional(0, 2)
    for plane in (tangential, radial):
        assert sp.factor(plane.subs(drive, 0)) == -1
    h = delta(tangential - radial) / (6 * q**2)
    # Initial acceleration uses the physical metric and proper time.
    gamma_rtt = f * (lapse**2).diff(r) / 2
    release = delta(r**2 * gamma_rtt / lapse**2)
    a = m - target
    d = q * (release - target) / r**3
    e = d + (1 - 2 * r**2) * a / (r**3 * q)
    z = n + target / (r * q**2)
    assert (
        sp.factor(e.diff(r) + 6 * q * (h - target / r**3) / r + a / (r**2 * q**3)) == 0
    )
    assert sp.factor(z.diff(r) - r * e / q**3 + a / (r**2 * q**4)) == 0

    # A conformal perturbation (1+drive*w)^2 of the spacetime metric
    # preserves all optical curvatures. Restoring areal radius requires
    # old radius rho = r(1-drive*w) to first order. The spatial response
    # need not vanish, so neither may the residual terms be dropped.
    w = sp.Function("w")(r)
    rho = r * (1 - drive * w)
    scale = 1 + drive * w
    change = {
        n: delta(sp.log(scale * sp.sqrt(1 - rho**2))),
        m: -r / 2 * delta((1 - rho**2) / (scale * rho.diff(r)) ** 2),
        target: 0,
    }
    assert sp.factor(h.subs(change).doit()) == 0
    assert sp.factor(e.subs(change).doit() - w / q) == 0
