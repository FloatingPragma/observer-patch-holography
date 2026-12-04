"""Check the Einstein-branch predictions in areal-radius and proper-clock observables."""

import sympy as s


def verify():
    r, a, b, mu, E = s.symbols("r a b mu E", positive=True)
    f = 1 - 2 * mu / r
    # Vacuum rr equation in areal gauge, normalized by the reference clock.
    assert s.simplify(s.diff(s.log(f) / 2, r) - mu / (r * (r - 2 * mu))) == 0
    # Radial geodesic first integral (dr/dτ)^2=E²−f, including the release
    # event by the smooth second-order equation. No test mass appears.
    assert s.simplify(s.diff(E**2 - f, r) / 2 + mu / r**2) == 0
    assert s.simplify((mu / (2 * r) ** 2) / (mu / r**2) - s.Rational(1, 4)) == 0
    # Reference clock round trip; the sender's proper hand multiplies this by sqrt(f(a)).
    primitive = r + 2 * mu * s.log(r - 2 * mu)
    assert s.simplify(s.diff(primitive, r) - 1 / f) == 0
    echo = 2 * (primitive.subs(r, b) - primitive.subs(r, a))
    proper_echo = s.sqrt(f.subs(r, a)) * echo
    assert s.simplify(echo.subs(mu, 0) - 2 * (b - a)) == 0
    assert (
        s.simplify(
            s.diff(proper_echo.subs(b, 2 * a), mu).subs(mu, 0) - (4 * s.log(2) - 2)
        )
        == 0
    )
    ratio = s.sqrt(f.subs(r, a) / f.subs(r, b))
    assert s.simplify(s.diff(ratio, mu).subs(mu, 0) + (1 / a - 1 / b)) == 0
    # Tangent bearings at distant surveyed ends. Expand the Schwarzschild
    # null orbit through first order and independently solve the two zero shifts.
    phi = s.symbols("phi", real=True)
    u0 = s.sin(phi) / b
    u1 = (3 + s.cos(2 * phi)) / (2 * b**2)
    assert s.trigsimp(s.diff(u1, phi, 2) + u1 - 3 * u0**2) == 0
    shifts = [-u1.subs(phi, v) / s.diff(u0, phi).subs(phi, v) for v in (0, s.pi)]
    assert s.simplify(shifts[1] - shifts[0] - 4 / b) == 0
    print(
        "Einstein branch verified: radial release, two-clock redshift, proper round-trip excess, and first-order light bending."
    )


if __name__ == "__main__":
    verify()
