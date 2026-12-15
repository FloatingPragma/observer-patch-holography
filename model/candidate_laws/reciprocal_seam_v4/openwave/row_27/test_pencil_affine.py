"""Independent Sachs calculation in affine distance, with launch energy one."""

from math import isclose, sqrt

from scipy.integrate import quad

from . import pencil_shape as ps

U, V = 1 / 4, 1 / 2


def shear(y):
    # On the reference ray (r dr/ds)^2 = (1+L²)r²-L².
    l2 = (U * y) ** 2 / (1 - U**2)
    g = 1 + l2
    h = sqrt(g * U**2 - l2)
    end = (sqrt(g * V**2 - l2) - h) / g

    def tidal(s):
        r = sqrt(((g * s + h) ** 2 + l2) / g)
        return s * (end - s) / r**5

    # The opposite screen eigenvalues are ±3μL²/r⁵. The common initial
    # slope and the variation of the final affine parameter cancel.
    return 6 * l2 * quad(tidal, 0, end, epsabs=1e-13)[0] / end


def test_affine_shear_and_finite_comparison():
    k2 = (U / V) ** 2 * (1 - V**2) / (1 - U**2)

    def integrand(y):
        return shear(y) / (y * sqrt((1 - y * y) * (1 - k2 * y * y)))

    finite = quad(integrand, 1 / 3, 1 / 2, epsabs=1e-13)[0]
    assert 0 < finite < shear(1 / 3) < shear(1 / 2)
    for got, want in zip(
        ps.slopes(), (shear(1 / 3), shear(1 / 2), finite), strict=True
    ):
        assert isclose(got, want, rel_tol=2e-10, abs_tol=2e-12)
