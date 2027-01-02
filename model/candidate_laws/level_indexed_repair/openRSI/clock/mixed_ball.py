"""Exact checks of the mixed-input calibration and a pair of contractions."""

from fractions import Fraction as F
from math import comb, prod

Z = (-1, F(-5, 8), 0, F(5, 8), 1)


def bernstein(values):
    # Quartic at 0, 1/4, 1/2, 3/4, 1. Convert by forward differences.
    a, b, c, d, e = values
    return (
        a,
        (-13 * a + 48 * b - 36 * c + 16 * d - 3 * e) / 12,
        (13 * a - 64 * b + 120 * c - 64 * d + 13 * e) / 18,
        (-3 * a + 16 * b - 36 * c + 48 * d - 13 * e) / 12,
        e,
    )


def check():
    for k in range(5):
        assert bernstein([F(j, 4) ** k for j in range(5)]) == tuple(
            F(comb(i, k), comb(4, k)) for i in range(5)
        )

    def cardinal(i, z):
        return prod((z - t) / (Z[i] - t) for j, t in enumerate(Z) if i != j)

    def lebesgue(z):
        return sum(abs(cardinal(i, z)) for i in range(5))

    def cover(fn, cuts):
        return [
            bernstein([fn(a + (b - a) * F(j, 4)) for j in range(5)])
            for a, b in zip(cuts, cuts[1:])
        ]

    cuts = [F(i, 16) for i in range(17)]
    bound = max(abs(x) for block in cover(lebesgue, cuts) for x in block)
    assert bound <= F(8, 5)
    assert 2 * bound < F(3322, 1000)
    print("Bound for five central samples", bound)

    # A=(17I+16X+14iY)/72, B=(14I+29X+29iY)/72.
    assert max(17 + 16 + 14, 14 + 29 + 29) <= 72

    def residual(x, y2, z2):
        # 25*72^2 times the residual, W=(13+12 z^2)/25.
        return 25 * ((17 + 16 * x) ** 2 + 196 * y2) - (13 + 12 * z2) * (
            (14 + 29 * x) ** 2 + 841 * y2
        )

    def q(x, t):
        return 2325 - 6700 * x + 1500 * x * x - 13773 * t + 9744 * x * t + 10092 * t * t

    # Biquadratic in x,t after substituting y^2=t-x^2 and z^2=1-t.
    for x in range(5):
        for t in range(3):
            assert residual(x, t - x * x, 1 - t) == q(x, t)
    # An indefinite Hessian puts both extrema on the boundary.
    assert 4 * 1500 * 10092 - 9744**2 < 0
    for fn in (lambda x: q(x, 1), lambda x: q(x, x * x)):
        assert (
            max(
                abs(x)
                for block in cover(fn, [F(i, 4) for i in range(-4, 5)])
                for x in block
            )
            == 3188
        )
    assert residual(F(1, 3), 0, 0) == 5188 and q(1, 1) == 3188
    print("Interior versus largest boundary residual", F(5188, 3188))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
