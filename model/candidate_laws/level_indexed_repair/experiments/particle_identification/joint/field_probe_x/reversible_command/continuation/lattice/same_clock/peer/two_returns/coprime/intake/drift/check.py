"""Sharp cumulative receipt-gap variation on Gravity's two-book projection."""

from fractions import Fraction as Q
from gzip import decompress
from itertools import pairwise
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOOPS = HERE.parents[11] / "tidal_shape" / "loops"
E = run_path(str(LOOPS / "exchange.py"))

# Positive ordinals are 27 to 12, negative ordinals 12 to 27.
# For each purchase A and C use the first certificate. B uses the second.
PROOFS = {
    "two": [
        (16, [(1, -2), (-2, 2), (2, -3)]),
        (4, [(1, -2), (-2, 2)]),
    ],
    "inside": [
        (Q(7056, 4225), [(9, -14), (-14, 16), (17, -22), (-22, 22)]),
        (Q(49, 8), [(9, -16), (-16, 17), (17, -19), (-19, 21), (21, -21)]),
    ],
    "collar": [
        (9, [(25, -26), (-26, 27), (27, -28), (-32, 34), (35, -37)]),
        (
            Q(46656, 4225),
            [(8, -9), (-9, 19), (27, -27), (-32, 34), (35, -36), (-36, 37)],
        ),
    ],
}


def variation(lengths):
    assert min(lengths) > 0
    return prod(max(x / y, y / x) for x, y in pairwise(lengths))


def nested(f, r, pairs):
    def mark(i):
        return f[i - 1] if i > 0 else r[-i - 1]

    knots = {}
    ratios = []
    end = stop = old = 0
    for i, j in pairs:
        x, y = mark(i)
        a, b = mark(j)
        assert i * j < 0 and x < a and y < b
        if ratios:
            assert end <= x and stop <= y
            assert old * i < 0
        end, stop, old = a, b, i
        d = Q(b - y, a - x)
        if ratios:
            assert d > ratios[-1] if i > 0 else d < ratios[-1]
        ratios.append(d)
        assert knots.setdefault(x, y) == y and knots.setdefault(a, b) == b
    return knots, ratios


def check(f, r, proof):
    target, pairs = proof
    knots, ratios = nested(f, r, pairs)
    assert variation(ratios) == target
    # Uniform Y spacing. Interpolate between contacts and extend end slopes.
    anchors = sorted(knots)

    def date(x):
        if x <= anchors[0]:
            return knots[anchors[0]] + ratios[0] * (x - anchors[0])
        if x >= anchors[-1]:
            return knots[anchors[-1]] + ratios[-1] * (x - anchors[-1])
        a, b = next((a, b) for a, b in pairwise(anchors) if a <= x <= b)
        return knots[a] + Q(x - a, b - a) * (knots[b] - knots[a])

    (L, *_), (U, *_) = E["limits"](f, r)
    strict = E["envelope"](
        [(b, a) for a, b in r], [(y, x) for x, y in f], Q(1), U / 2, 2 * L
    )
    assert all(strict[x] < y for x, y in f)
    assert all(strict[x] > y for x, y in r)
    assert all(date(x) <= y for x, y in f)
    assert all(date(x) >= y for x, y in r)

    def value(weight):
        dates = [date(x) + weight * (strict[x] - date(x)) for x in sorted(strict)]
        return variation([b - a for a, b in pairwise(dates)])

    assert value(0) == target
    assert target < value(Q(1, 10**12)) < target + Q(1, 10**6)
    return " ".join(map(str, ratios)), target


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = json.loads(decompress((LOOPS / "source.json.gz").read_bytes()))
    for kind, proofs in PROOFS.items():
        for arm in "ABC":
            f, r = E["read"](rows[E[arm]], kind)
            print(kind, arm, *check(f, r, proofs[arm == "B"]))
