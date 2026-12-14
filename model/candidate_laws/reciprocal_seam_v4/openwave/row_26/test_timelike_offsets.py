"""Rational checks of the additive origin bounds in timelike_offsets.md."""

from fractions import Fraction as Q
from itertools import product
import json
from math import factorial, sqrt
from pathlib import Path

E, F = Q("5.2e-8"), Q("1.01e-7")


def sine(z, terms):
    assert 0 < z < 1
    return sum(
        (-1) ** i * z ** (2 * i + 1) / factorial(2 * i + 1) for i in range(terms)
    )


def check_boxes(arm, eps):
    # Use the printed pitch and current only as candidate box centres.
    # Prove containment independently from both signs' fringes and raw hits.
    a = arm["pairs"][0][0]["pitch"]
    ys = [pair[0]["current"][1] for pair in arm["pairs"]]
    for x, y, pair in zip((a, 2 * a, 4 * a), ys, arm["pairs"], strict=True):
        for sign, row in zip((1, -1), pair, strict=True):
            cosine, quadrature = row["fringe"]
            assert 5 * (cosine - eps) > 1
            u = sign * (5 * quadrature - 1)
            assert sine(x - E, 5) < u - 5 * eps
            assert u + 5 * eps < sine(x + E, 6)
            first, second = row["hits"]
            v = sign * 5 * (second[1] - first[1])
            assert abs(v - y) + 10 * eps < F
    return a, ys


def inverse_squares(x, radius):
    assert x > radius > 0
    return (1 / (x + radius) ** 2, 1 / (x - radius) ** 2)


def bounds(a, ys):
    y1, y2, y3 = ys
    assert a > 10 * E
    lower = (y2 - y1 - 2 * F) / (a + 2 * E)
    upper = (y3 - y2 + 2 * F) / (2 * a - 2 * E)
    assert lower > upper > 0
    # A shift >= a-E makes the positive arm rise too fast.
    assert (Q("1.9") * a - E) * lower > y3 - y1 + 2 * F
    shift = (E * (lower + upper) + 2 * F) / (lower - upper)
    assert E < shift < a - E
    xs = [inverse_squares(x, E + shift) for x in (a, 2 * a, 4 * a)]
    vs = [inverse_squares(y, F) for y in ys]
    assert xs[0][0] > xs[1][1] and xs[1][0] > xs[2][1]
    residuals = [
        w - v + (b - c) * (u - v) / (a0 - b)
        for a0, b, c in product(*xs)
        for u, v, w in product(*vs)
    ]
    return shift, min(residuals), max(residuals)


def test_current_rules_out_both_offsets():
    path = Path(__file__).with_name("timelike_probe.json")
    data = json.loads(path.read_bytes(), parse_float=Q)
    assert data["holders"][4] == 1239 and data["error_per_probability"] == Q("1e-8")
    assert [arm["f"] for arm in data["arms"]] == [-1, 0]
    for arm, cap, threshold in zip(
        data["arms"], ("1.409e-7", "2.006e-7"), (".000802", ".007987"), strict=True
    ):
        s, lo, _ = bounds(*check_boxes(arm, data["error_per_probability"]))
        assert s < Q(cap)
        assert lo > Q(threshold)


def test_compatible_displaced_curve():
    # Both origins vary. Squaring establishes compatibility with the exact
    # curve even though the nominal centres were rounded.
    a, constant = Q(".02"), Q(".0008")
    xs = (a, 2 * a, 4 * a)
    ys = [Q(str(x / sqrt(2 * (constant + x * x)))) for x in xs]
    cap, lo, hi = bounds(a, ys)
    for shift, drift in product((Q("-3e-9"), Q("3e-9")), (Q("-1e-8"), Q("1e-8"))):
        for x, y in zip(xs, ys, strict=True):
            for sign in (1, -1):
                z = x - sign * shift
                centre = y - sign * drift
                assert z > 0 and centre > F
                assert (
                    (centre - F) ** 2
                    < z**2 / (2 * (constant + z**2))
                    < (centre + F) ** 2
                )
        assert abs(shift) <= cap and lo <= 0 <= hi
