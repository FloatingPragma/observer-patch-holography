"""Worst-case squared-range errors for the regular tetrahedron and two-radius test."""

from fractions import Fraction
from math import sqrt


def scalar_error(radius, eps, *, raw=False):
    """Exact sharp bound at a regular flat reference in this error regime."""
    if radius <= 0 or not 0 <= 3 * eps <= radius**2:
        raise ValueError("Require radius > 0 and 0 ≤ error ≤ radius²/3")
    return (32 if raw else 22) * 27 * eps / (8 * radius**4)


def two_radius_error(inner, eps, *, raw=False):
    return 2 * scalar_error(inner, eps, raw=raw) + scalar_error(2 * inner, eps, raw=raw)


def positive_weights(survey, eps, *, raw=False):
    """Sufficient condition to extend the upper estimate to a perturbed reference."""
    h = survey["projected_min"]
    w = survey["weights"]
    k = 2 if raw else 1.5
    if h <= k * eps:
        return False
    swing = sqrt(3 / 4) * eps * (4 + k * sqrt(sum(v * v for v in w))) / (h - k * eps)
    return min(w) > swing


if __name__ == "__main__":
    for raw in (False, True):
        for eps in (Fraction("0.000034"), Fraction("0.00000001")):
            r = Fraction(1, 50)
            vals = (
                scalar_error(r, eps, raw=raw),
                scalar_error(2 * r, eps, raw=raw),
                two_radius_error(r, eps, raw=raw),
            )
            print("raw" if raw else "final", float(eps), *map(float, vals))
