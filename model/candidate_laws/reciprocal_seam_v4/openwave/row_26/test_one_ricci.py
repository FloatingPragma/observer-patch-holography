"""Static spherical response checks for one_ricci.md. No field equation is used."""

from functools import cache
from math import exp

import pytest
import sympy as sp

from .release_count import BANDS, response


def test_connection_release_and_single_diamond():
    time, r, angle, azimuth, t = sp.symbols("T r theta phi t")
    x = (time, r, angle, azimuth)
    log_n, f, n, p = (sp.Function(s)(r) for s in ("logN", "F", "n", "p"))
    g = (-sp.exp(2 * log_n), 1 / f, r**2, r**2 * sp.sin(angle) ** 2)

    @cache
    def gamma(a, b, c):
        def dg(i, j, k):
            return g[i].diff(x[k]) if i == j else 0

        return (dg(a, c, b) + dg(a, b, c) - dg(b, c, a)) / (2 * g[a])

    def ric(i, j):
        return sp.cancel(
            sum(
                gamma(k, i, j).diff(x[k])
                - gamma(k, i, k).diff(x[j])
                + sum(
                    gamma(k, i, j) * gamma(h, k, h) - gamma(k, i, h) * gamma(h, k, j)
                    for h in range(4)
                )
                for k in range(4)
            )
        )

    assert ric(0, 1) == ric(0, 2) == ric(1, 2) == 0
    rn, re = -ric(0, 0) / g[0], ric(1, 1) / g[1]
    # Negative of the released areal acceleration times r^2.
    full = -(r**2) * gamma(1, 0, 0) / g[0]
    assert sp.cancel(full.diff(r) / r**2 - rn + full * (rn + re) / (2 * r * f)) == 0
    q2 = 1 - r**2
    boost = r**2 / (2 * q2)

    def slope(expr):
        arm = expr.subs({f: q2 * (1 + 2 * t * p), log_n: sp.log(q2) / 2 + t * n}).doit()
        return sp.cancel(arm.diff(t).subs(t, 0))

    d = slope(full)
    assert sp.cancel(d - r**2 * (q2 * n.diff(r) - 2 * r * p)) == 0
    static, radial = slope(rn), slope(re)
    assert sp.cancel(d.diff(r) / r**2 - static - boost * (static + radial)) == 0

    # For arbitrary tangential Ricci, one tilted direction in the moving frame.
    tangential = sp.Symbol("delta_R22")
    b, c = sp.Rational(1, 6) + 5 * boost / 3, sp.Rational(1, 3)
    tilted = (1 + b + c) * static + b * radial + c * tangential
    scalar = -static + radial + 2 * tangential
    assert sp.cancel(6 * tilted - scalar - 10 * d.diff(r) / r**2) == 0

    # Static observers alone could see either sign at constant D = 1.
    extra = (r - sp.Rational(7, 20)) ** 3
    base = -1 / (r * q2)
    control = {n: base + extra, p: base + q2 * extra.diff(r) / (2 * r)}
    assert sp.cancel(d.subs(control).doit()) == 1
    unboosted = sp.cancel(static.subs(control).doit())
    assert (
        unboosted.subs(r, sp.Rational(3, 10)) * unboosted.subs(r, sp.Rational(2, 5)) < 0
    )


def means(n, p):
    return [
        u * v * response(u, v, n, p, step=1e-6)["inward_mean"] for u, v in BANDS[-2:]
    ]


def test_sharp_bracket_and_hidden_bump():
    # D varies only in the unsampled gap. Both extrema attain the mean bounds.
    def step(r):
        z = min(1.0, max(0.0, (r - 0.25) / 0.15))
        return z**3 * (10 - 15 * z + 6 * z * z)

    for start, end in ((1, 2), (2, 1)):
        assert means(
            lambda r: 0, lambda r: -(start + (end - start) * step(r)) / (2 * r**3)
        ) == pytest.approx([start, end], abs=1e-8)

    # n=p adds (q²n)' to the pull. A smooth bump b in q²n changes D
    # by r² b' and leaves every endpoint in the two bands unchanged.
    def arm(r):
        z = 16 * r - 5
        bump = exp(1 - 1 / (1 - z * z)) if abs(z) < 1 else 0.0
        return (-1 / r + bump) / (1 - r * r)

    assert means(arm, arm) == pytest.approx([1, 1], abs=1e-8)

    def local_d(r):
        h = 1e-6
        return (
            r * r * ((1 - r * r) * (arm(r + h) - arm(r - h)) / (2 * h) - 2 * r * arm(r))
        )

    centre = 5 / 16
    assert local_d(centre - 1 / 32) > 1 > local_d(centre + 1 / 32)
    assert local_d(centre) == pytest.approx(1, abs=1e-8)
