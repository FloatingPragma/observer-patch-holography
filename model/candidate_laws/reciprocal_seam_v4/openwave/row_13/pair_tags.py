"""Joint colour names on the three even pairs. Integer weights before normalization."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from math import isqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SOURCE = "05d54770a33f822f20ef9dc599cb94834bc17abd8171837dd935ce832b875c7e"
NAMES = tuple(product(range(3), repeat=2))


def expansion():
    """Terms of det squared, grouped by the three unordered pairs."""
    poly = Counter()
    for left, right in product(permutations(range(3)), repeat=2):
        word = tuple(tuple(sorted(p)) for p in zip(left, right, strict=True))
        poly[word] += (-1) ** sum(
            a > b
            for col in (left, right)
            for i, a in enumerate(col)
            for b in col[i + 1 :]
        )
    norm = sum(
        Fraction(x * x, 2 ** sum(i != j for i, j in word)) for word, x in poly.items()
    )
    assert norm == 18
    return poly


def rates(poly, names):
    """Sum signed powers of the cube root of unity. Squared denominator 3888."""
    total = [0, 0, 0]
    copied = 0
    for word, x in poly.items():
        power = 0
        for (i, t), pair in zip(names, word, strict=True):
            if i in pair:
                break
            n = pair.count((i + 2) % 3)
            x *= (-1) ** n
            power += t * n
        else:
            total[power % 3] += x
            copied += x * x
    u, v, w = total
    return u * u + v * v + w * w - u * v - v * w - w * u, copied


def kind(names):
    if len(set(names)) < 3:
        return "repeat"
    return (
        "line" if all(sum(x) % 3 == 0 for x in zip(*names, strict=True)) else "allowed"
    )


def floor_ppm(table, scale):
    a, b, c, d = table
    t = a + b
    sq = (a - b) ** 2 + (2 * c - t) ** 2 + (2 * d - t) ** 2
    # Deduct four times 1e-8 for numerical reconstruction.
    return (t - isqrt(sq) - 1 - 8 * scale // 10**8) * 10**6 // (2 * scale)


def result():
    raw = OUT.with_name("tagged_open.json").read_bytes()
    assert sha256(raw).hexdigest() == SOURCE
    data = json.loads(raw)
    poly = expansion()
    counts = {k: [0, 0, 0] for k in ("allowed", "line", "repeat")}
    for names in product(NAMES, repeat=3):
        row = counts[kind(names)]
        row[0] += 1
        for i, v in enumerate(rates(poly, names), 1):
            row[i] += v
    return dict(
        tagged_open_sha256=SOURCE,
        columns=["triples", "intact", "copied"],
        denominator=3888,
        counts=counts,
        success_floor_ppm={
            k: {s: floor_ppm(data[s][k], data["scale"]) for s in "NP"}
            for k in ("free_both", "marked_repeat")
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2) + "\n")
