"""Exact work of a repeated sharp transfer on the uniform three-direction field."""

from fractions import Fraction as F
from math import comb, sqrt

from flint import fmpz_mat, fmpz_poly

LENGTHS = (8, 16, 32, 64, 128)
SPACINGS = (1, 2, 3)


def moments(order, distance):
    """Integrate λ (λ+δ−5)^j cos(sk) in the two horizontal bands and normal angle."""
    # Closed walks from a honeycomb site. Pairing two of the three step types
    # leaves the sum of squared binomial coefficients in the paired positions.
    walks = [sum(comb(n, k)**2*comb(2*k, k) for k in range(n+1))
             for n in range(order//2+2)]
    horizontal = [3*walks[j//2] if j % 2 == 0 else walks[j//2+1]
                  for j in range(order)]
    expand = fmpz_mat(order, order)
    depth = fmpz_mat(order, distance)
    for j in range(order):
        binomial = 1
        for k in range(j+1):
            expand[j, k] = binomial*horizontal[j-k]
            if j-2*k in range(distance):
                depth[j, j-2*k] = (-1)**j*binomial
            binomial = binomial*(j-k)//(k+1)
    return expand*depth


def correlations(distance, spacings=SPACINGS):
    """Electric addition against a displaced copy in the invariant quadratic form."""
    if distance < 1 or min(spacings) < 1:
        raise ValueError("Check number of visits and clocks")
    order = 2*(distance-1)*max(spacings)
    data = {n: [F(1)] for n in spacings}
    if not order:
        return data
    mu = moments(order, distance)
    x = fmpz_poly([0, 1])
    old, now = fmpz_poly([2]), 7-x
    for m in range(2, order+1):
        old, now = now, (7-x)*now-36*old
        for n in spacings:
            s, rem = divmod(m, 2*n)
            if rem or s >= distance:
                continue
            scale = 2*6**m
            poly, rest = divmod(now-scale, 5+x)
            if rest:
                raise ValueError("Static projection did not cancel")
            inner = sum(poly[j]*mu[j, s] for j in range(m))
            data[n].append(F(int(inner), scale))
    return data


def cost(sequence, length):
    """One unit of measured charge is three electric thirds."""
    if not 1 <= length <= len(sequence):
        raise ValueError("Missing earlier transfers")
    return (length*sequence[0]+2*sum((length-j)*sequence[j] for j in range(1, length)))/12


def radiation_floor(length, spacing, degree=3):
    return length*degree/(120*(1+spacing*sqrt(2/3)))


if __name__ == "__main__":
    for spacing, values in correlations(max(LENGTHS)).items():
        print(spacing, [float(cost(values, length)) for length in LENGTHS])
