"""Exact inversion of weighted equal-helicity two-photon angular exposures."""

from fractions import Fraction as F
from math import acos, degrees, prod, sqrt


def angular_readings(cuts, spectrum):
    return [sum(a / (1 - u * x) for x, a in spectrum) for u in cuts]


def moments(cuts, readings):
    """Integrate x**k / product(1-u*x) using partial fractions."""
    assert len(readings) == len(cuts) == len(set(cuts))
    assert all(0 < u < 1 for u in cuts)
    factors = [
        y / prod(1 - v / u for v in cuts if v != u)
        for u, y in zip(cuts, readings, strict=True)
    ]
    return [
        sum(c / u**k for u, c in zip(cuts, factors, strict=True))
        for k in range(len(cuts))
    ]


def solve(matrix, column):
    """Solve a nonsingular leading moment system with exact arithmetic."""
    rows = [row + [value] for row, value in zip(matrix, column, strict=True)]
    for k in range(len(rows)):
        pivot = rows[k][k]
        assert pivot > 0
        rows[k] = [value / pivot for value in rows[k]]
        for i in range(len(rows)):
            if i != k:
                rows[i] = [
                    a - rows[i][k] * b for a, b in zip(rows[i], rows[k], strict=True)
                ]
    return [row[-1] for row in rows]


def resolved_polynomial(cuts, readings):
    """Lowest monic polynomial with zero integrated square, low power first.

    Requires readings admitted by a nonzero positive mixture on (0,1).
    None means more distinct support than the finite order tested.
    """
    mu = moments(cuts, readings)
    assert mu[0] > 0
    for n in range(1, (len(mu) - 1) // 2 + 1):
        h = [mu[i : i + n] for i in range(n)]
        coeff = solve(h, [-v for v in mu[n : 2 * n]]) + [F(1)]
        residual = sum(c * mu[n + i] for i, c in enumerate(coeff))
        assert residual >= 0
        if residual == 0:
            return coeff
    return None


def evaluate(poly, x):
    return sum(c * x**i for i, c in enumerate(poly))


def tolerance(cuts, readings):
    """Relative error allowed on each yield to separate its reciprocal from a line."""
    lo, mid, hi = cuts
    low_yield, mid_yield, high_yield = readings
    chord = ((hi - mid) / low_yield + (mid - lo) / high_yield) / (hi - lo)
    centre = 1 / mid_yield
    return (centre - chord) / (centre + chord)


def main():
    cuts = [F(i, 8) for i in range(1, 8)]
    planted = [(1 - F(j, 5) ** 2, F(2 + j)) for j in range(1, 5)]
    for n in range(1, 4):
        subset = planted[:n]
        settings = cuts[: 2 * n + 1]
        observations = angular_readings(settings, subset)
        poly = resolved_polynomial(settings, observations)
        assert len(poly) == n + 1 and all(evaluate(poly, x) == 0 for x, _ in subset)
        assert resolved_polynomial(settings, [3 * y for y in observations]) == poly
        assert (
            resolved_polynomial(settings, angular_readings(settings, planted[: n + 1]))
            is None
        )
        print(f"{len(settings)} readings recover a degree-{n} mass polynomial:", poly)
    x, weight = planted[0]
    assert angular_readings(cuts, [(x, weight), (x, weight)]) == angular_readings(
        cuts, [(x, 2 * weight)]
    )
    near = (x - F(1, 10**9), F(1, 10**9))
    assert (
        resolved_polynomial(cuts[:3], angular_readings(cuts[:3], [planted[0], near]))
        is None
    )
    # A single mass of one at W=10 or 5 matches two masses of one and two at W=10.
    mixed_energies = [(1 - F(4, W**2), a) for W, a in ((10, 3), (5, 4))]
    assert angular_readings(cuts, mixed_energies) == angular_readings(cuts, planted[:2])
    W = 250.0
    speeds = [1 - (2 * m / W) ** 2 for m in (0.51099895, 105.6583755)]
    born = [(x, sqrt(x) * (1 - x * x)) for x in speeds]
    for cut, interval in (
        ((0.25, 0.5, 0.75), (1.3e-5, 1.4e-5)),
        ((0.25, 0.75, 0.9999), (0.0978, 0.0979)),
    ):
        err = tolerance(cut, angular_readings(cut, born))
        assert interval[0] < err < interval[1]
        print(
            f"250 MeV illustration: outer edge {degrees(acos(sqrt(cut[-1]))):.3f} degrees, relative yield tolerance {err:.8f}."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
