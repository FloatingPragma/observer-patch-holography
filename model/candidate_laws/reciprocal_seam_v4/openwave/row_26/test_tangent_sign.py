"""Direct static polar Einstein components, including changes of the local frame."""

import sympy as s


def test_null_changes_from_the_polar_metric():
    r, t, mass = s.symbols("r t T", positive=True)
    psi = s.Function("psi")(r)
    q = 1 - r**2
    m = mass - r**2 * q * psi.diff(r) - r**3 * psi
    n = -mass / (r * q) + psi / q  # A constant normalization of time drops out.
    f = q - 2 * t * m / r
    h = -r / q + t * n.diff(r)  # radial derivative of log N
    rest = (1 - f) / r**2 - f.diff(r) / r
    radial = (f - 1) / r**2 + 2 * f * h / r
    tangent = f * (h.diff(r) + h**2 + h / r) + f.diff(r) * (h + 1 / r) / 2

    def change(expr):
        return expr.diff(t).subs(t, 0)

    assert s.cancel(change(rest) - 2 * m.diff(r) / r**2) == 0
    assert s.cancel(change(rest + radial) + 2 * q * psi.diff(r, 2)) == 0
    assert s.cancel(change(rest + tangent) + 2 * psi.diff(r) / r) == 0


def test_all_radial_boosts_can_pass():
    r = s.Symbol("r", positive=True)
    u, v = s.Rational(1, 4), s.Rational(1, 2)
    psi = (r - u) * (v - r) / r
    m = -(r**2) * (1 - r**2) * psi.diff(r) - r**3 * psi
    rest = 2 * m.diff(r) / r**2
    assert psi.subs(r, u) == psi.subs(r, v) == 0
    assert s.cancel(rest - (5 / r - s.Rational(9, 2))) == 0
    assert s.cancel(psi.diff(r, 2) + 2 * u * v / r**3) == 0
    assert psi.diff(r).subs(r, u) > 0 > psi.diff(r).subs(r, v)
    assert s.cancel(rest.subs(r, u) - 2 * psi.diff(r).subs(r, u) * 2 / u) < 0
