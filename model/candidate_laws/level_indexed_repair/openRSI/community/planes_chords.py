"""PC-91359. Rational replay of the one-direction deletion theorem."""

from fractions import Fraction as F
from itertools import product
from math import isqrt

C, S = F(399, 401), F(40, 401)
X, Y = (F(1), F(0)), (F(0), F(1))
QUARTER = [(F(40, 41), F(9, 41)), (F(4, 5), F(3, 5)), (F(3, 5), F(4, 5))]
ALICE = QUARTER + [Y] + [(-a, b) for a, b in reversed(QUARTER)]
BOB = ALICE + [X, (C, S), (C, -S), (-C, S)]
SIGNS = (-1, 1)


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]


def transform(u):
    return C * u[0], S * u[1]


def chords(points):
    """Successive half-turn chords. Input ordered by angle in [0, pi)."""
    result = []
    for a, b in zip(points, points[1:] + [tuple(-x for x in points[0])]):
        assert a[0] * b[1] > a[1] * b[0]
        result.append(((b[0] - a[0]) / 2, (b[1] - a[1]) / 2))
    return result


def brackets(q):
    """Enclose the transformed half-chord norm with exact rationals."""
    square = dot(transform(q), transform(q))
    scale = 10**8
    k = isqrt(square.numerator * scale**2 // square.denominator)
    lo, hi = F(k, scale), F(k + 1, scale)
    assert lo**2 <= square <= hi**2
    return lo, hi


def model(anchor):
    # Reinstating the anchor in the original polygon exceeds budget.
    full = chords([anchor] + ALICE)
    assert sum(brackets(q)[0] for q in full) > 1
    qs = chords(ALICE)
    masses = [brackets(q)[1] for q in qs]
    assert sum(masses) < 1
    masses[-1] += 1 - sum(masses)
    moment = [dot(transform(anchor), transform(q)) for q in qs]
    records = []
    for k, (r, m) in enumerate(zip(masses, moment)):
        assert abs(m) <= r
        for side in SIGNS:
            signs = [1] + [side if k < i else -side for i in range(len(ALICE))]
            records.append(((r + side * m) / 2, signs))
    assert sum(mass for mass, _ in records) == 1
    for v in BOB:
        target = dot(transform(anchor), v)
        moments = [dot(transform(q), v) for q in qs]
        lo, hi = [], []
        for r, m, h in zip(masses, moment, moments):
            lo.append(-r + abs(m + h))
            hi.append(r - abs(m - h))
        assert sum(lo) <= target <= sum(hi)
        span = sum(hi) - sum(lo)
        f = (target - sum(lo)) / span if span else F(0)
        means = []
        for a, b, r, m, h in zip(lo, hi, masses, moment, moments):
            assert a <= b
            g = a + f * (b - a)
            for side in SIGNS:
                den = r + side * m
                num = g + side * h
                assert abs(num) <= den
                means.append(num / den if den else F(0))
        for i, u in enumerate([anchor] + ALICE):
            for a, b in product(SIGNS, repeat=2):
                actual = sum(
                    mass * (1 + b * a * signs[i] * mean) / 4
                    for (mass, signs), mean in zip(records, means)
                )
                assert actual == (1 + a * b * dot(transform(u), v)) / 4


def main():
    assert C**2 + S**2 == 1 and S / C < F(173, 1000)
    # For the full arc bound, log(9) < 11/5 as exp(11/5) > 9.
    term = total = F(1)
    for k in range(1, 10):
        term *= F(11, 5 * k)
        total += term
    assert total > 9
    h, w = QUARTER[0]
    assert (1 + h) / w == 9
    assert C * h + S * w + S**2 / (2 * C) * (F(11, 5) - h) < 1
    anchors = [X, (F(9999, 10001), F(200, 10001))]
    assert all(dot(v, v) == 1 for v in ALICE + BOB + anchors)
    for anchor in anchors:
        model(anchor)
    n = 4 * len(anchors) * (len(ALICE) + 1) * len(BOB)
    print(f"PC-91359 deletion model verified {n} joint probabilities.")


if __name__ == "__main__":
    main()
