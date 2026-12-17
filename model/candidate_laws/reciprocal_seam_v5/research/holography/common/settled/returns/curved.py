"""A conditional de Sitter comparison using a common extra random threshold.

The trial angle satisfies tan(Hd/2)=1/7. All dimensionless HW are rational.
Only the optional conversion of a count to bit lengths needs the angle.
"""

import json
from fractions import Fraction as F
from itertools import combinations
from math import atan, floor, isqrt, log, pi

from ..meanexit import local
from ..walk import survey as walk
from . import prefix as p
from . import survey as s


def power(n):
    a, b = 1, 0
    for k in range(n):
        a, b = 7 * a - b, a + 7 * b
    return a, b


def weight(a, k, b):
    if not a < k < b:
        return F(0)
    m, n = abs(2 * k - a - b), b - a
    # exp(iy)=(7+i)/sqrt(50), so the common denominator cancels.
    c, t = power(n)
    return F(power(m)[0] * 50 ** ((n - m) // 2) - c, t)


def prefix_count(right, cutoff, threshold, y):
    # right contains (index in the local appointment list, hop index)
    # for each right departure from this contact. Stop on the boundary.
    z = 50 / 49 if y else 1
    assert y in (0, atan(1 / 7))
    q = sum(z**j for j, t in right if t < cutoff)
    return floor(q * (1 / (7 * y) if y else 1) + threshold)


def recover(ratio):
    # Exact for a trial where cos(Hd) is rational.
    w = 1 + 4 * ratio**2
    root = F(isqrt(w.numerator), isqrt(w.denominator))
    assert root**2 == w
    return (1 + root) / (4 * ratio)


def result():
    y = atan(1 / 7)
    assert 10 * y < pi / 2
    raw = s.read()
    other = p.ruler()
    n = 0
    for names, ranks in (
        (raw["line"], raw["visits"]),
        (other["homes"], other["order"]),
    ):
        layers = walk.register(names, ranks)
        for a, k, b in combinations(range(11), 3):
            mean = local.trial(layers, a, k, b, appointment=F(50, 49))
            assert mean / 7 == weight(a, k, b)
            assert local.trial(layers, a, k, b) / 2 == s.exposure(a, b, k)
            n += 1
    records = {}
    for c in (5, 6, 7):
        for r in (2, 3):
            a, b = c - r, c + r
            dr = weight(a, 7, b) - weight(a, 5, b)
            records[f"{a}-{b}"] = {
                "H_delta_W": str(dr),
                "slope_nats": float(dr) * log(2) / (2 * y),
            }
    ratio = weight(4, 7, 10) - weight(4, 5, 10)
    ratio /= weight(5, 7, 9) - weight(5, 5, 9)
    assert ratio == F(50 * power(4)[1], power(6)[1]) and ratio > F(2, 3)
    recovered = recover(ratio)
    assert recovered == F(24, 25)
    # Hold the radius 4 and 5 cuts out of the two-radius inversion.
    reciprocals = [F(1), 1 / ratio]
    held = {}
    for m in (4, 5):
        pred = 2 * recovered * reciprocals[-1] - reciprocals[-2]
        a, b = 5 - m, 5 + m
        measured = (weight(a, 7, b) - weight(a, 5, b)) / (
            weight(3, 7, 7) - weight(3, 5, 7)
        )
        assert measured == 1 / pred
        held[f"{a}-{b}"] = str(measured)
        reciprocals.append(pred)
    return {
        "recovered_cosine": str(recovered),
        "held_relative_to_radius_two": held,
        "manifest": s.stream.PIN,
        "trial_tan_half_angle": "1/7",
        "checked": n,
        "cuts": records,
        "ratio": str(ratio),
        "flat_ratio": "2/3",
    }


if __name__ == "__main__":
    print(json.dumps(result(), indent=2))
