"""Exact controls for constant angular gains and delay derivatives of power."""

import sympy as sp

x, z, Y, t = sp.symbols("x z Y t", positive=True)
ell = (z + 1 / z) / 2
target = Y * z - (z**2 + 1) / 2
b0, c0, a1, b1, c1, d1, a2, b2, c2, d2 = sp.symbols("b0 c0 a1 b1 c1 d1 a2 b2 c2 d2")
gains = [(2 * b0, b0, c0, 0), (a1, b1, c1, d1), (a2, b2, c2, d2)]
third = sp.Rational(1, 3)
fit = [
    (2, 1, -1, 0),
    (2 * third, 0, 2 * t / 3, 0),
    (-2 * (1 - t) / 9, -(1 - t) / 9, third, -t / 3),
]


def kernel(j, coeff):
    # Direct half trace on the unit radial tangent (rx,x) and two transverse
    # unit vectors, with one directional sample. The rim moves at fixed area.
    a, b, c, d = coeff
    r = sp.sqrt(1 - x**-2)
    mu = (1 - z / x) / r
    radial = x**2 * (a * r**2 + b + c * r * mu + d * mu**2)
    transverse = b + d * (1 - mu**2) / 2
    trace = sp.cancel(radial + 2 * transverse)
    rim = sp.cancel(x ** (j + 2) * r**2 * transverse).subs(x, Y)
    volume = sp.integrate(sp.expand(x ** (j - 1) * trace), (x, ell, Y))
    return sp.expand((-1) ** j * sp.diff(sp.expand(volume - rim), z, j))


def test_first_derivative_insufficient():
    def witness(k):
        return sp.expand(
            3 * Y * k.coeff(z, 1)
            + (4 * Y**2 - 1) * (k.coeff(z, -4) + k.coeff(z, 2))
            + 3 * (k.coeff(z, -2) + k.coeff(z, 0))
        )

    assert witness(kernel(0, gains[0]) + kernel(1, gains[1])) == 0
    assert witness(target) == Y**2 - 1


def test_one_rim_and_held_rim():
    error = sp.expand(sum(kernel(j, coeff) for j, coeff in enumerate(fit)) - target)
    assert error == (1 - t * Y**2) / 3
    assert error.subs(t, Y**-2) == 0
    assert error.subs({t: sp.Rational(15, 16), Y: 2 / sp.sqrt(3)}) == -sp.Rational(
        1, 12
    )
    raw = kernel(0, (2, 1, -1, 0))
    assert sp.expand(raw + ell**2 - 1 - target) == 0


def test_volume_and_exterior_coefficients():
    m, r, L, E, H = sp.symbols("m r L E H", positive=True)
    # Moments of d^j h²/ds^j on full support, before multiplying by m^j.
    moments = [(L, E, H), (0, -L, -2 * E), (0, 0, 2 * L)]
    expected = [
        ((b0 + c0) / 2, -c0),
        (c1 / 2 + 2 * d1, -3 * d1),
        (2 * d2, 0),
    ]
    for j, (coeff, row) in enumerate(zip(gains, moments, strict=True)):
        a, b, c, d = coeff
        k = kernel(j, coeff)
        A, B = k.coeff(Y, 2), k.coeff(Y, 1).coeff(z, 1)
        assert (A, B) == expected[j]
        remainder = sp.expand(k - A * Y**2 - B * Y * z)
        assert not remainder.has(Y)
        assert (
            sp.expand(
                sum(
                    (-1) ** abs(i) * remainder.coeff(z, 2 * i) / (2 * i + 1)
                    for i in range(-j - 1, 2)
                )
            )
            == 0
        )

        # Differentiate the physical radius in the original coframe, invert
        # its radial metric and compare F at the same final areal radius.
        l0, e, h = row
        P = m**j * m * l0 / r
        V = m**j * (m * l0 - e) / r**2
        Q = m**j * (m * l0 - 2 * e + h / m) / r**3
        rho = r * (b * P + d * (P - Q) / 2)
        dr = sp.Matrix([-r, 1])
        delta = sp.Matrix([m * rho.diff(m) - r * rho.diff(r), rho.diff(r)])
        g = sp.diag(-1, 1)
        dg = sp.Matrix([[2 * a * P, c * V], [c * V, 2 * (b * P + d * Q)]])
        dF = (2 * dr.T * g * delta - dr.T * g * dg * g * dr)[0] + 2 * r * rho
        assert sp.expand(-r * dF / 2 - (2 * A * m * L + B * E)) == 0
