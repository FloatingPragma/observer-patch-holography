"""Exact volume and rigorous area bounds for two effective clock geometries."""

from fractions import Fraction as Q
from itertools import product
from math import comb, prod


HALF_WIDTH = Q(1, 8)
FACE_CENTRE = (1, 0, 0)
INTERIOR_CENTRE = (Q(1, 2), 0, 0)


def bump(x):
    return max(Q(0), 1 - x * x) ** 4


def profile(point, centre):
    return prod(bump((x - y) / HALF_WIDTH) for x, y in zip(point, centre, strict=True))


def area_factor(density):
    """Enclose density^(2/3) between consecutive fixed-point rationals."""
    scale = 2**30
    target = density**2 * scale**3
    low, high = 0, 2 * scale
    assert low**3 <= target < high**3
    while high - low > 1:
        mid = (low + high) // 2
        if mid**3 <= target:
            low = mid
        else:
            high = mid
    return Q(low, scale), Q(high, scale)


def area_change(epsilon, subdivisions=64):
    # The bump decreases along either axis in the positive quadrant of the face.
    samples = [bump(Q(i, subdivisions)) for i in range(subdivisions + 1)]
    values = {
        (i, j): area_factor(1 + epsilon * x * y)
        for i, x in enumerate(samples)
        for j, y in enumerate(samples)
    }
    lower = upper = Q(0)
    for i, j in product(range(subdivisions), repeat=2):
        near, far = values[i, j], values[i + 1, j + 1]
        lower += min(near[0], far[0]) - 1
        upper += max(near[1], far[1]) - 1
    factor = 4 * (HALF_WIDTH / subdivisions) ** 2
    return lower * factor, upper * factor


def run():
    # Exact polynomial integral of (1 - x²)^4 from -1 to 1.
    integral = sum(Q(2 * (-1) ** k * comb(4, k), 2 * k + 1) for k in range(5))
    full = (HALF_WIDTH * integral) ** 3
    assert integral == Q(256, 315)
    # Half the face-centred bump lies inside the box. All of the second fits.
    assert -1 < INTERIOR_CENTRE[0] - HALF_WIDTH < INTERIOR_CENTRE[0] + HALF_WIDTH
    assert INTERIOR_CENTRE[0] + HALF_WIDTH < 1 - HALF_WIDTH
    inside_face, inside_compensator = full / 2, full / 2
    assert Q(2, 3) * (HALF_WIDTH * integral) ** 2 == Q(2048, 297675)
    # Compress the normal coordinate, preserving volume for every integer n.
    n = 65_536
    assert n * (HALF_WIDTH / n) * HALF_WIDTH**2 * integral**3 / 2 == full / 2
    lower_density = 1 + Q(n, 2) * bump(Q(1, 2)) ** 2
    assert lower_density**2 > (1 + 3 / HALF_WIDTH**2) ** 3
    for x in [(0, 0, 0), *product((-1, 1), repeat=3)]:
        for centre in (FACE_CENTRE, INTERIOR_CENTRE):
            # A whole open neighbourhood of each clock stays undisturbed.
            assert max(abs(z - c) for z, c in zip(x, centre, strict=True)) > HALF_WIDTH
            assert profile(x, centre) == 0
    assert profile(FACE_CENTRE, FACE_CENTRE) == 1
    for epsilon in (Q(-1, 2), Q(0), Q(1, 2)):
        depth = 8 + epsilon * (inside_face - inside_compensator)
        assert depth == 8
        if not epsilon:
            continue
        lo, hi = area_change(epsilon)
        assert lo < hi and (lo > 0 if epsilon > 0 else hi < 0)
        print(f"epsilon {epsilon}, volume {depth}, area minus 24 in [{lo}, {hi}]")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions for the geometry control")
    run()
