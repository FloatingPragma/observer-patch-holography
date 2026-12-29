"""Exact reference dipole weights from a normalized continuum-space 2p,m=0 input."""

from fractions import Fraction as F
from math import comb, factorial


def radial_strength(n, ell):
    """Squared integral of r^3 R_nl(r) R_21(r) in Bohr-radius units."""
    # R_21 = r exp(-r/2)/sqrt(24). Expand the other Laguerre polynomial.
    degree = n - ell - 1
    if degree < 0:
        return F(0)
    beta = F(1, 2) + F(1, n)
    integral = F(0)
    for k in range(degree + 1):
        laguerre = F((-1) ** k * comb(n + ell, degree - k), factorial(k))
        power = 4 + ell + k
        integral += (
            laguerre * F(2, n) ** (ell + k) * factorial(power) / beta ** (power + 1)
        )
    norm_squared = F(2, n) ** 3 * F(factorial(degree), 2 * n * factorial(n + ell))
    return norm_squared * integral**2 / 24


def weight(n):
    # <r²> = 30 in 2p; the full z-dipole norm is (1/3+4/15)*30 = 18.
    return (radial_strength(n, 0) / 3 + F(4, 15) * radial_strength(n, 2)) / 18


if __name__ == "__main__":
    for level in (3, 4, 5, 6):
        print(level, weight(level), f"{100 * float(weight(level)):.5f}%")
