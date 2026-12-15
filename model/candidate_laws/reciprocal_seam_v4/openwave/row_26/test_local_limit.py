"""Exact clock inversion, curvature, chart change and fixed-volume signs."""

from sympy import (
    Function,
    Matrix,
    Rational as Q,
    diag,
    diff,
    pi,
    simplify,
    sqrt,
    symbols,
)

from . import diamond_frames as frames

m, t, B, C = symbols("m t B C", real=True)


def delta(x):
    return simplify(diff(x, t).subs(t, 0))


def response(b, c):
    # Flat slices, arbitrary lapse N and spatial scale a. Ricci components
    # are evaluated in the orthonormal frame of each geometry.
    lapse = (1 - t * b * m**4) / m
    a = (1 + t * c * m**4) / m
    rate = diff(lapse, m) / lapse
    p = diff(a, m) / a
    r0 = 3 * (-diff(p, m) - p**2 + rate * p) / lapse**2
    rs = (diff(p, m) + 3 * p**2 - rate * p) / lapse**2
    scalar = 3 * rs - r0
    return delta(r0 + scalar / 2 - 3), delta(rs - scalar / 2 + 3)


def test_ten_local_durations_and_sign_margin():
    rate = Matrix([-B * m**4 * (4 * u[0] ** 2 - 1) / 3 for u in frames.FRAMES])
    strain = frames.design(frames.FRAMES).inv() * (-2 * rate)
    assert strain == frames.pack(2 * B * m**4 * diag(1, Q(1, 3), Q(1, 3), Q(1, 3)))
    assert simplify((frames.design([frames.REVERSE]) * strain)[0] + 2 * rate[-1]) == 0
    g = Q(5, 3) ** 2
    assert (4 * g - 1) / 3 == Q(91, 27)
    zero = g + (g - 1) / 4
    assert zero == Q(29, 9)
    assert ((4 * g - 1) / 3 - zero) / (1 + zero) == Q(2, 57)


def test_curvature_and_event_gauge():
    rho, p = response(B, C)
    assert simplify(rho - 6 * (B - 4 * C) * m**4) == simplify(3 * p - rho) == 0
    constant = symbols("constant")
    xi = -(B + C) * m**5 / 5 + constant
    f = (B - 4 * C) * m**5 / 5 - constant
    factor = m + t * (xi + f)
    assert delta((1 + t * diff(xi, m)) / factor) == -B * m**3
    assert delta(1 / factor) == C * m**3
    for c, k in [(B / 3, -2 * B), (-B, 30 * B)]:
        assert simplify(rho.subs(C, c) - k * m**4) == 0
        assert (
            simplify(
                (2 * m * diff(f, m, 2) - 5 * diff(f, m)).subs(C, c) / 15 - k * m**4 / 30
            )
            == 0
        )
    b = Function("b")(m)
    assert simplify(response(b, b / 3)[0] + 2 * m**4 * diff(m * b, m)) == 0
    k = symbols("k")
    alt = constant / m - k / 2
    assert response(alt, alt / 3) == (k * m**4, k * m**4 / 3)


def test_cap_transfer():
    x, center, h = symbols("x center h", positive=True)
    q = sqrt(1 - x**2)
    alpha = -B / 15
    gain = alpha * (center / q) ** 4 + h * q
    integral = x**3 * (alpha * center**4 / q**3 + h) / 3
    assert simplify(diff(integral, x) - x**2 * gain / q) == 0
    area = -8 * pi * x**2 * gain + 24 * pi * q * integral / x
    entropy = 8 * pi**2 * (x * center / q) ** 4 / 15
    assert simplify(area / entropy) == B / pi
