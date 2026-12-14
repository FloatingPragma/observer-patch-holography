"""Rational controls of the spherical inference, without a gravity simulation."""

from fractions import Fraction as F
from itertools import product


def q(x, z, gamma=2):
    """z = radial coordinate / sqrt(3). Second entry is sqrt(3) X_0r."""
    a, b, c, d = x
    t = gamma**2 - 1
    assert 3 * z**2 <= t <= 3
    return (1 + t) * a + 2 * gamma * z * b + 3 * z**2 * c + (t - 3 * z**2) * d


def weights(z, gamma):
    t = gamma**2 - 1
    return 1 - t / 3, z**2 / 2 + gamma * z / 4, z**2 / 2 - gamma * z / 4, t / 3 - z**2


def test_oblique_scalar_and_hidden_flux():
    for a, f, c, d in product(range(-2, 3), repeat=4):
        # Here f = X_0r, before scaling.
        plus, minus = [4 * a + sign * 4 * f + c + 2 * d for sign in (1, -1)]
        assert F(plus + minus, 4) - F(3 * a, 2) == F(a + c + 2 * d, 2)
        assert F(plus - minus, 8) == f
    # Rest and positive oblique both zero. Unknown flux conceals a scalar -2.
    a, f, c, d = 0, 1, -4, 0
    assert a == 4 * a + 4 * f + c + 2 * d == 0
    assert F(a + c + 2 * d, 2) == -2
    # Sharp cap witness also saturates the radial stress error.
    x = -1, 0, F(5, 3), F(5, 3)
    assert (x[0] + x[2] + 2 * x[3]) / 2 == 2
    for gamma in [F(k, 20) for k in range(20, 41)]:
        assert -1 <= q(x, 0, gamma) <= 1


def test_continuous_interpolation_and_sharp_worst_case():
    for i in range(10, 21):
        g = F(i, 10)
        for j in range(-10, 11):
            z = F(j, 10)
            if 3 * z * z > g * g - 1:
                continue
            w = weights(z, g)
            assert sum(abs(k) for k in w) <= F(5, 4)
            for a, plus, minus, tangent in product((-1, 1), repeat=4):
                x = (
                    a,
                    F(plus - minus, 8),
                    F(plus + minus - 8 * a, 6),
                    F(tangent - 4 * a, 3),
                )
                assert [q(x, k) for k in (1, -1, 0)] == [plus, minus, tangent]
                assert q(x, z, g) == sum(
                    c * v for c, v in zip(w, (a, plus, minus, tangent), strict=True)
                )
    assert q((0, F(1, 4), 0, F(1, 3)), F(1, 2)) == F(5, 4)

    # A transverse asymmetry hidden in all four samples appears when the
    # tangential axis of the held sample is turned through ninety degrees.
    def diagonal(d1, d2, z, axis):
        return (3 - 3 * z * z) * (d1, d2)[axis]

    x = 0, 0, 0, 1
    assert all(diagonal(1, 0, z, 0) == q(x, z) for z in (-1, 0, 1))
    assert diagonal(1, 0, F(1, 2), 1) - q(x, F(1, 2)) == F(-9, 4)


def test_pressure_and_held_acceleration():
    # A plus radial alone cannot separate flux and radial stress.
    x = 0, 3, -4, 0
    assert x[0] == q(x, 1) == 0 and q(x, -1) == -24
    # Interior and exterior rest uncertainties may have either sign.
    for a, r_plus, r_minus, bulk in product((-1, 1), repeat=4):
        pressure = F(r_plus + r_minus - 8 * a, 6)
        assert abs(pressure) <= F(5, 3)
        assert abs(F(bulk, 6) + pressure / 2) <= 1
