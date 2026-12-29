"""Exact finite inversion of two angular scans and precision controls in MeV."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import prod


def angular(speeds):
    """Forward, right-angle coefficients in the massless one-species forward unit."""
    forward = sum(speeds)
    cubic_sum = sum(b**3 for b in speeds)
    return forward, forward - cubic_sum / 2


def polynomial(forward, side, upper_forward, upper_side, r):
    """Return the monic cubic coefficients in descending powers of the first speeds.

    Necessary algebra on a common three-species Born sector. Admissibility also
    requires three physical roots and agreement of the regenerated upper scan.
    """
    if not 0 < r < 1:
        raise ValueError("The two energies must increase strictly.")
    f, g = forward, upper_forward
    k, h = 2 * (f - side), 2 * (g - upper_side)
    a = 1 - r
    p, q = (f**3 - k) / 3, (g**3 - h) / 3
    c = (g**2 - 3 * a - r * f**2) / 2
    slope = r * (a + r * f**2 - g**2)
    if slope > -8 * a * r:
        raise ValueError("The forward readings violate the common three-speed bound.")
    offset = (
        c**2 - 2 * g**2 * c + 2 * g * q - 3 * a**2 - 2 * a * r * f**2 - 2 * r**2 * f * p
    )
    e = -offset / slope
    return (1, -f, e, p - f * e)


def rational_case(parameters):
    # With W/V=1/2, setting t=2b'+b gives 2b'-b=3/t.
    r = Q(1, 4)
    speeds = [(t - 3 / t) / 2 for t in parameters]
    higher = [(t + 3 / t) / 4 for t in parameters]
    assert all(0 < b <= 1 for b in speeds)
    assert all(z**2 == 1 - r + r * b**2 for b, z in zip(speeds, higher, strict=True))
    f, side = angular(speeds)
    g, upper_side = angular(higher)
    assert f > 2 and 3**2 < 12  # Three true species give F(2V) <= 3.
    # Integrate the normalized angular coefficient over cos(theta) with
    # its uniform measure and convert to one massless integrated species.
    integrated = (f - sum(b**3 for b in speeds) / 3) * Q(3, 2)
    assert integrated == sum(b * (3 - b * b) / 2 for b in speeds)
    c = polynomial(f, side, g, upper_side, r)
    expected = (
        1,
        -sum(speeds),
        sum(speeds[i] * speeds[j] for i, j in ((0, 1), (0, 2), (1, 2))),
        -prod(speeds),
    )
    assert c == expected
    for b in speeds:
        assert ((c[0] * b + c[1]) * b + c[2]) * b + c[3] == 0
    print(
        "Exact speed roots",
        *map(str, speeds),
        "; 4m²/W²",
        *(str(1 - b * b) for b in speeds),
    )


def forecast(energy, mass_squares):
    speeds = [(1 - 4 * s / energy**2).sqrt() for s in mass_squares if 4 * s < energy**2]
    return angular(speeds)


def resolve_simple_roots(coefficients):
    """Isolate three distinct interior speeds using only the cubic coefficients."""
    _, b, c, v = coefficients
    delta = (b * b - 3 * c).sqrt()
    endpoints = [Decimal(0), (-b - delta) / 3, (-b + delta) / 3, Decimal(1)]
    assert endpoints == sorted(endpoints)

    def cubic(z):
        return ((z + b) * z + c) * z + v

    roots = []
    for left, right in zip(endpoints, endpoints[1:]):
        sign = cubic(left) > 0
        assert cubic(left) * cubic(right) < 0
        for _ in range(195):
            mid = (left + right) / 2
            if (cubic(mid) > 0) == sign:
                left = mid
            else:
                right = mid
        roots.append((left + right) / 2)
    return roots


def resolution_controls():
    # Central mass values used in ../count.py. These are external target inputs.
    d = Decimal
    with localcontext() as context:
        context.prec = 64
        m = [d(v) for v in ("0.51099895000", "105.6583755", "1776.93")]
        squares = [v * v for v in m]
        # Keep BOTH low-scan readings with one exactly massless species.
        w = d(4000)
        f, side = forecast(w, squares)
        g, upper_side = forecast(2 * w, squares)
        cubic = polynomial(f, side, g, upper_side, d("0.25"))
        roots = resolve_simple_roots(cubic)
        reconstructed = sorted(w * (1 - b * b).sqrt() / 2 for b in roots)
        assert max(abs(v - u) for v, u in zip(reconstructed, m, strict=True)) < d(
            "1e-45"
        )
        print(
            "Noiseless two-energy mass reconstruction, MeV:",
            *(f"{v:.11f}" for v in reconstructed),
        )
        s = f - 1
        product = (s**3 - (2 * (f - side) - 1)) / (3 * s)
        gap = (s**2 - 4 * product).sqrt()
        corrected = [(s + gap) / 2, (s - gap) / 2]
        assert all(0 < b <= 1 for b in corrected)
        competitor = [d(0), *(w * w * (1 - b * b) / 4 for b in corrected)]
        print("Massless rival, MeV:", *(f"{x.sqrt():.12f}" for x in competitor))
        print("Reference angular forecasts and absolute massless-rival differences:")
        high_errors = []
        for scale in ("4000", "8000", "16000", "1.5", "3"):
            energy = d(scale)
            outcomes = forecast(energy, squares)
            alternate = forecast(energy, competitor)
            differences = [abs(a - b) for a, b in zip(outcomes, alternate, strict=True)]
            print(
                f"{energy} MeV:",
                *(f"{v:.12f}" for v in outcomes),
                "difference",
                *(f"{v:.4E}" for v in differences),
            )
            if energy == 4000:
                assert max(differences) < d("1e-60")
            if energy >= 4000:
                high_errors.extend(differences)
        assert d("5.5e-12") < max(high_errors) < d("5.6e-12")
        lo, _ = forecast(d("1.5"), squares)
        hi, _ = forecast(d(3), squares)
        assert lo > 0 and hi**2 < 3
        recovered = d("0.75") * (1 - lo**2).sqrt()
        assert abs(recovered - m[0]) < d("1e-60")
        print(
            "Low energy, one active species: recovered rest energy",
            f"{recovered:.11f}",
            "MeV.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rational_case((Q(5, 2), Q(8, 3), Q(11, 4)))
    rational_case((Q(3), Q(8, 3), Q(8, 3)))  # Massless and repeated roots.
    rational_case((Q(11, 4),) * 3)  # The forward inequality is saturated.
    try:
        polynomial(Q(5, 2), Q(3, 2), Q(13, 5), Q(8, 5), Q(1, 4))
    except ValueError as error:
        print("Inconsistent two-energy forward readings rejected:", error)
    else:
        raise AssertionError("An inconsistent scan survived.")
    resolution_controls()
