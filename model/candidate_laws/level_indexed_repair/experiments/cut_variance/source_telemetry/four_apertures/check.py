"""Enclose finite aperture controls and check the twelve paid source identifications."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, permutations
import json
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        choices = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(choices), max(choices))

    def reciprocal(self):
        assert self.lo > 0
        return Interval(1 / self.hi, 1 / self.lo)

    def midpoint(self):
        return (self.lo + self.hi) / 2


def point(value):
    return Interval(Q(value), Q(value))


def kernel(x):
    """F(x) is decreasing in c=sqrt(1-x) for 0 < c < 1."""
    assert 0 < x < 1
    square = 1 - x
    scale = 10**24
    floor = isqrt(square.numerator * scale**2 // square.denominator)
    low, high = Q(floor, scale), Q(floor + 1, scale)
    assert 0 < low and low**2 <= square <= high**2 and high <= 1
    return Interval((1 - high) ** 2 / (2 * high), (1 - low) ** 2 / (2 * low))


def determinant(rows):
    n = len(rows)
    result = point(0)
    for perm in permutations(range(n)):
        inversions = sum(i > j for i, j in combinations(perm, 2))
        term = prod((rows[i][k] for i, k in enumerate(perm)), start=point(1))
        result = result - term if inversions % 2 else result + term
    return result


def minor(matrix, rows, columns):
    return determinant([[matrix[i][j] for j in columns] for i in rows])


def dot(weights, entries):
    return sum((w * x for w, x in zip(weights, entries, strict=True)), start=point(0))


def source_reports():
    readings = json.loads((HERE.parent / "receipts.json").read_bytes())
    for seed in (1499, 1500, 1501):
        for mask in (0, 4, 8, 12):
            bits = readings[f"{seed}/{mask}/on"]["receiverReadings"]
            assert set(bits) == {"4", "6"}
            assert all(1 <= v["queryEntry"] <= 160 for v in bits.values())
            decoded = 4 * (1 - bits["4"]["answer"]) + 8 * (1 - bits["6"]["answer"])
            assert decoded == mask


def optical_control(bands):
    ts = [Q(1, 8), Q(7, 20), Q(5, 8), Q(1)]
    matrix = [
        [
            sum((kernel(t * z) for z in band), start=point(0)) * point(Q(1, len(band)))
            for band in bands
        ]
        for t in ts
    ]
    # All minors, not only the determinant of the complete matrix.
    for k in range(1, 5):
        subsets = list(combinations(range(4), k))
        assert all(minor(matrix, i, j).lo > 0 for i in subsets for j in subsets)
    # Three-aperture ambiguity: positive endpoint masses make p+q vanish
    # at the first three apertures, leaving an independently enclosed fourth.
    cofactors = [
        minor(matrix, range(3), [k for k in range(4) if k != j]) for j in range(4)
    ]
    masses = [c * cofactors[0].reciprocal() for c in cofactors]
    p = [row[3] * masses[3] - row[2] * masses[2] for row in matrix]
    q = [row[1] * masses[1] - row[0] * masses[0] for row in matrix]
    assert all(v.lo <= 0 <= v.hi for v in [p[i] + q[i] for i in range(3)])
    fourth = p[3] + q[3]
    predicted = determinant(matrix) * cofactors[0].reciprocal()
    assert fourth.lo > 0 and max(fourth.lo, predicted.lo) <= min(
        fourth.hi, predicted.hi
    )

    # Freeze the two readout combinations using pilot p,q. The midpoint
    # coefficients are exact rationals. Apply them to the enclosing intervals.
    pairs = list(combinations(range(4), 2))

    def strength(pair):
        i, j = pair
        return abs(
            p[i].midpoint() * q[j].midpoint() - p[j].midpoint() * q[i].midpoint()
        )

    i, j = max(pairs, key=strength)
    a = [q[j].midpoint(), -q[i].midpoint()]
    b = [-p[j].midpoint(), p[i].midpoint()]
    products = []
    for sign in (1, -1):
        weights = [point(x + sign * y) for x, y in zip(a, b, strict=True)]
        products.append(dot(weights, [p[i], p[j]]) * dot(weights, [q[i], q[j]]))
    assert products[0].lo > 0 and products[1].hi < 0

    # With only two apertures, choose the two response vectors both equal
    # to (-1,1), so every population variance contrast is nonnegative.
    for far, near in ((0, 1), (2, 3)):
        denom = minor(matrix, (0, 1), (far, near)).reciprocal()
        mfar = (matrix[0][near] + matrix[1][near]) * denom
        mnear = (matrix[0][far] + matrix[1][far]) * denom
        for row, wanted in zip(matrix[:2], (-1, 1), strict=True):
            value = row[near] * mnear - row[far] * mfar
            assert value.lo <= wanted <= value.hi
    return float(fourth.midpoint()), (i + 1, j + 1)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Verification requires assertions")
    source_reports()
    for width in (0, Q(1, 100)):
        bands = [
            (z - width, z + width) for z in (Q(3, 25), Q(33, 100), Q(11, 20), Q(9, 10))
        ]
        fourth, pair = optical_control(bands)
        print(
            f"half-width in inverse squared radius {width}: fourth response {fourth:.10g}, pilot pair {pair}"
        )
