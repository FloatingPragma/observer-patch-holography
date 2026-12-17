"""Differentiate at fixed s. Check response, parity and the forced even term."""

from fractions import Fraction as F

import sympy as sy

from . import overlap as o


def test_conformal_normal():
    b, d, z = sy.symbols("b d z", nonzero=True)
    x = d * b * b
    g = 1 - z * x / (1 + x**2)
    c = -g.diff(b, 2) / g**2 + 3 * g.diff(b) ** 2 / (2 * g**3)
    assert sy.cancel(c / (2 * d * z) - o.ratio(x, z)) == 0
    for strength in [F(1, 4), F(4, 9)]:
        for step in [F(1, 32), F(1, 1000), F(1, 10**8)]:
            odd = (o.ratio(step, strength) + o.ratio(-step, strength)) / 2
            assert odd == o.signed(step**2, strength**2)
            assert 8 * step**2 < 1 - odd < 16 * step**2
    assert 0 < o.deficit(o.equal.D) < o.deficit(F(1))


def test_forced_terms():
    b, k, a, h = sy.symbols("b k a h")
    g = 1 - k * b**2 + a * b**4 + h * b**6
    c = -g.diff(b, 2) / g**2 + 3 * g.diff(b) ** 2 / (2 * g**3)
    jet = c.series(b, 0, 5).removeO().expand()
    assert jet.coeff(b, 0) == 2 * k
    assert jet.coeff(b, 2) == 10 * k * k - 12 * a
    assert jet.subs(a, 0).coeff(b, 4) == 24 * k**3 - 30 * h


def test_common_trace_on_cuts():
    # Compute the spatial Laplacian and the spacetime gradient in s and B.
    s, b, a, A, C = sy.symbols("s b a A C", nonzero=True)
    W = a * s * b**2
    U = 1 + W / 2 + A * W**2 + C * W**3
    lap = (
        (1 - s * s) * U.diff(s, 2)
        - 2 * s * b * U.diff(s, b)
        - b * b * U.diff(b, 2)
        - 3 * (s * U.diff(s) + b * U.diff(b))
    )
    square = (
        (1 - s * s) * U.diff(s) ** 2
        - 2 * s * b * U.diff(s) * U.diff(b)
        - b * b * U.diff(b) ** 2
    )
    T = sy.expand(3 * (U * U - 1) + 2 * U * lap - 3 * square)
    assert sy.expand(T.coeff(b, 2) + 12 * a * s) == 0
    second = sy.cancel(T.coeff(b, 4) / (a * s) ** 2)
    third = sy.cancel(T.coeff(b, 6) / (a * s) ** 3)
    assert sy.cancel(second + 90 * A - (4 * A - sy.Rational(3, 4)) / s**2) == 0
    assert sy.cancel(third + 192 * C + 6 * A - (12 * C - 4 * A) / s**2) == 0
    # The single-drive angular coefficient forces A by itself.
    contrast = sy.expand(2 * U * U.diff(b, 2))
    assert sy.solve(contrast.coeff(b, 2), A) == [-sy.Rational(1, 24)]
    assert (
        sy.cancel(
            second.subs(A, -sy.Rational(1, 24))
            - (sy.Rational(15, 4) - 11 / (12 * s * s))
        )
        == 0
    )
    # For complementary gates the paired comparison fixes C once A is known.
    assert sy.solve(contrast.coeff(b, 4).subs(A, sy.Rational(3, 8)), C) == [
        -sy.Rational(7, 80)
    ]
    assert (
        sy.cancel(
            third.subs({A: sy.Rational(3, 8), C: -sy.Rational(7, 80)})
            - (291 - 51 / s**2) / 20
        )
        == 0
    )


def test_one_repricing_for_both_tilts():
    # The centred metric is F = 1 - z s x/(1+x²), x = t B², t=E/14.
    # Recompute geometry with an independent series variable t at fixed B,s.
    b, s, z, t = sy.symbols("b s z t", nonzero=True)
    Fmetric = 1 - z * s * t * b**2 / (1 + t * t * b**4)
    U = (Fmetric ** (-sy.Rational(1, 2))).series(t, 0, 4).removeO()
    L = (
        (1 - s * s) * U.diff(s, 2)
        - 2 * s * b * U.diff(s, b)
        - b * b * U.diff(b, 2)
        - 3 * (s * U.diff(s) + b * U.diff(b))
    )
    n2 = (
        (1 - s * s) * U.diff(s) ** 2
        - 2 * s * b * U.diff(s) * U.diff(b)
        - b * b * U.diff(b) ** 2
    )
    residual = (
        3 * (U * U - 1) + 2 * U * L - 3 * n2 + 12 * b * b * U * U.diff(b, 2)
    ).expand()
    assert residual.coeff(t, 1) == 0
    w = z * s * b * b
    assert sy.cancel(residual.coeff(t, 2) / w**2 - (105 + 3 / s**2) / 4) == 0
    assert (
        sy.cancel(
            residual.coeff(t, 3) / w**3 - (327 + 9 / s**2 - 480 / (z * s) ** 2) / 4
        )
        == 0
    )
