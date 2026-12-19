"""Exact bounds on the two curvatures reached by Stig Norland's E232 bond probes.

See README.md for the symmetry reduction, metric and the independent ring model.
Only the decimal display uses floating point.
"""

from fractions import Fraction as Q

J, KAPPA, G = Q(1, 10), Q(7, 20), Q(1, 2500)
WEIGHT = KAPPA * Q(128, 27)


def gradient(t, adjacent):
    """Derivative in one defect coordinate c, evaluated at c1 = c2 = -t."""
    s = 1 - 4 * t
    neighbors = 5 * (2 - adjacent) + adjacent * s
    return (
        -4 * J * s
        + WEIGHT * t * (1 - t * t) ** 2 * (1 - 16 * t * t)
        - 4 * G * neighbors
    )


def diagonal(low, high):
    """Lower bound on the unnormalized diagonal. Reverse endpoints for an upper bound."""
    x, y = low**2, high**2
    return -16 * J + WEIGHT * (54 * x + 112 * x**3 - 1 - 165 * y**2)


def bounds(adjacent):
    """Bound the two curvatures and the response to changing bond 8–0."""
    lo, hi = Q(23, 100), Q(1, 4)
    # The negative derivative of gradient in t is the smaller eigenvalue
    # before normalization. Its positive lower bound proves a unique root here.
    if not (
        gradient(lo, adjacent) > 0 > gradient(hi, adjacent)
        and diagonal(lo, hi) > 16 * G * adjacent
    ):
        raise ArithmeticError("Cannot isolate the symmetric stationary branch")
    for _ in range(44):
        mid = (lo + hi) / 2
        if gradient(mid, adjacent) > 0:
            lo = mid
        else:
            hi = mid
    coupling = 16 * G * adjacent
    modes = tuple(
        (
            (1 - hi**2) * (diagonal(lo, hi) + shift) / 4,
            (1 - lo**2) * (diagonal(hi, lo) + shift) / 4,
        )
        for shift in (-coupling, coupling)
    )

    # The diagonal entry of the inverse is half the sum of inverse eigenvalues.
    # Each inverse decreases with h. Use the upper bound on h first.
    response = tuple(
        200 * G * (1 / (h - coupling) + 1 / (h + coupling))
        for h in (diagonal(hi, lo), diagonal(lo, hi))
    )
    return modes, response


def checked(interval, lower, upper):
    lo, hi = interval
    if not (Q(lower) < lo <= hi < Q(upper) and hi - lo < Q(1, 10**12)):
        raise ArithmeticError(interval)
    return f"{float((lo + hi) / 2):.10f}"


if __name__ == "__main__":
    for adjacent, label, curvature_range, response_range in (
        (0, "separated", ("0.21291", "0.21292"), ("0.17744", "0.17745")),
        (1, "adjacent", ("0.26360", "0.26662"), ("0.14194", "0.14195")),
    ):
        modes, response = bounds(adjacent)
        print(label, "curvatures", *(checked(m, *curvature_range) for m in modes))
        print(label, "bond response", checked(response, *response_range))
