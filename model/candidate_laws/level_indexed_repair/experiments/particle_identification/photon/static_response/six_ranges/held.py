"""Predict station 5's reading at 0 without using either withheld edge 05 or 35."""

from fractions import Fraction as Q
from itertools import combinations
from math import isqrt


class Interval:
    """Outward enclosures with rational endpoints, including square roots."""

    def __init__(self, lo, hi=None):
        if isinstance(lo, Interval):
            self.lo, self.hi = lo.lo, lo.hi
        else:
            self.lo = Q(lo)
            self.hi = self.lo if hi is None else Q(hi)
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        other = Interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return self + (-Interval(other))

    def __mul__(self, other):
        other = Interval(other)
        ends = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(ends), max(ends))

    def inverse(self):
        assert self.lo * self.hi > 0
        return Interval(1 / self.hi, 1 / self.lo)

    def square(self):
        small = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(small, max(self.lo**2, self.hi**2))

    def root(self):
        assert self.lo >= 0
        scale = 10**15

        def lower(value):
            return Q(isqrt(value.numerator * scale**2 // value.denominator), scale)

        return Interval(lower(self.lo), lower(self.hi) + Q(1, scale))


def anchor_plane(counts, offset, anchors):
    """Return the projected coordinates and squared height above three anchors."""
    a, i, j = anchors

    def squared_range(u, v):
        signal = Interval(counts[u][v]) - offset
        assert signal.lo > 0
        return signal.inverse().square()

    g11, g22 = squared_range(a, i), squared_range(a, j)
    g12 = (g11 + g22 - squared_range(i, j)) * Q(1, 2)
    gram_det = g11 * g22 - g12.square()
    assert gram_det.lo > 0

    def inner(u, v):
        # Coordinates below are dot products with the two spanning edges.
        return (
            u[0] * v[0] * g22 + u[1] * v[1] * g11 - (u[0] * v[1] + u[1] * v[0]) * g12
        ) * gram_det.inverse()

    def project(h):
        diagonal = squared_range(a, h)
        coords = (
            (g11 + diagonal - squared_range(i, h)) * Q(1, 2),
            (g22 + diagonal - squared_range(j, h)) * Q(1, 2),
        )
        return coords, diagonal - inner(coords, coords)

    return inner, project


def held_ranges(counts, polynomial):
    """Two rigorous bounds in count units; supply the 01234 volume polynomial."""
    limit = min(counts[i][j] for i, j in combinations(range(5), 2))
    intervals = polynomial.intervals(eps=Q(1, 10**11), sup=limit)
    fits = []
    for (lo, hi), multiplicity in intervals:
        assert multiplicity == 1 and hi < limit
        offset = Interval(lo, hi)
        _, tetrahedron = anchor_plane(counts, offset, (0, 1, 2))
        _, height = tetrahedron(3)
        if height.hi < 0:
            continue
        assert height.lo > 0
        # The four points span a positive definite 3D Gram minor. The five-
        # point determinant vanishes, so its remaining Schur complement is zero.
        fits.append(offset)
    assert len(intervals) == 2 and len(fits) == 1
    (offset,) = fits

    # The data about station 5 available to the buyer stop at its ranges to
    # 1, 2 and 4. Its height above their plane has either sign.
    inner, project = anchor_plane(counts, offset, (1, 2, 4))
    u, height0 = project(0)
    v, height5 = project(5)
    delta = (u[0] - v[0], u[1] - v[1])
    parallel = inner(delta, delta)
    assert height0.lo > 0 and height5.lo > 0
    roots = (height0.root(), height5.root())
    predictions = []
    for vertical in (roots[0] + roots[1], roots[0] - roots[1]):
        distance = (parallel + vertical.square()).root()
        reading = offset + distance.inverse()
        predictions.append((reading.lo, reading.hi))
    return tuple(sorted(predictions))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from geometry import interpolate_volume, read_archive

    _, response, _ = read_archive("books.json.gz")
    # Blank the withheld entries before calibration, including the unused 35.
    counts = [
        [
            None if i == j or {i, j} in ({0, 5}, {3, 5}) else 816 * value
            for j, value in enumerate(row)
        ]
        for i, row in enumerate(response["one"])
    ]
    calibration = interpolate_volume(counts, (0, 1, 2, 3, 4))
    bounds = held_ranges(counts, calibration)
    for lo, hi in bounds:
        # Round outwards in the printed decimal statement as well.
        low = (lo * 10**6).__floor__()
        high = (hi * 10**6).__ceil__()
        print(
            f"816 G05 between {low // 10**6}.{low % 10**6:06d}"
            f" and {high // 10**6}.{high % 10**6:06d}"
        )
    actual = 816 * response["one"][0][5]
    assert actual == 168 and bounds[0][1] < actual < bounds[1][0]
    print("The withheld reading is", actual)
