"""Use only the source's own appointments for the weighted local visit sum."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path

from ..walk import survey

SOURCE = Path(__file__).resolve().parents[1] / "walk" / "readings.json"


def solve(coeffs, col):
    a = [row + [F(v)] for row, v in zip(coeffs, col, strict=True)]
    for i, row in enumerate(a):
        if row[i] <= 0:
            raise ValueError("nonpositive pivot in positive resolvent")
        a[i] = [x / row[i] for x in row]
        for j, current in enumerate(a):
            if i != j:
                a[j] = [y - current[i] * z for y, z in zip(current, a[i], strict=True)]
    return [r[-1] for r in a]


def trial(
    layers, a, x, b, appointment=F(1), step=F(1), terminal=None, derivative=False
):
    # Allow two independent clocks. One counts a wrap of the local schedule.
    # The other counts measured hops. On closed paths two hops equal one wrap.
    points = range(a + 1, b)
    coeffs = []
    rate = []
    rhs = []
    for i in points:
        row = [F(j == i) for j in points]
        rates = [F(0) for _ in points]
        target = F(i == x and terminal is None)
        for side in [0, 1]:
            j, gap = survey.next_at(layers, i, side)
            assert j == i + 2 * side - 1
            wrap = (survey.phase(layers, i) + gap) // len(layers)
            factor = step * appointment**wrap / 2
            if j in points:
                row[j - a - 1] -= factor
                rates[j - a - 1] += factor * wrap / appointment
            elif j == terminal:
                target += factor
        coeffs.append(row)
        rate.append(rates)
        rhs.append(target)
    v = solve(coeffs, rhs)
    if derivative:
        assert terminal is None
        v = solve(
            coeffs, [sum(a * b for a, b in zip(row, v, strict=True)) for row in rate]
        )
    return v[x - a - 1]


def lengths(g, dg):
    product = 1 + 3 * dg / g
    n = 2 * product / g
    delta = n * n - 4 * product
    assert delta.denominator == 1 and delta >= 0
    j = isqrt(delta.numerator)
    assert j * j == delta and (n - j) % 2 == 0
    return int((n - j) / 2), int((n + j) / 2)


def prediction(u, v, z):
    d = [F(1), F(1)]
    for i in range(2, u + v):
        d.append(d[i - 1] - z * d[i - 2] / 4)
    return d[u - 1] * d[v - 1] / d[u + v - 1]


def local(pin):
    raw = json.loads(SOURCE.read_text())
    assert raw["manifest_sha256"] == pin
    c = F(24, 25)
    z = 2 / (1 + c)
    assert z == F(50, 49)
    result = {
        "cosine": str(c),
        "weight_per_local_appointment": str(z),
        "columns": [
            "a",
            "x",
            "b",
            "local_visit_sum_mean",
            "variance",
            "weighted_CFT_kernel_times_H",
            "left_exit",
            "right_exit",
            "count",
            "sum_appointment_indices",
        ],
        "extension_sha256": raw["extension_sha256"],
    }
    for key in ["guide", "fork"]:
        d = raw[key]
        layers = survey.register(d["names"], d["order"])
        assert layers == d["layers"]
        checks = []
        assert [(a, x, b) for a, x, b, *_ in d["trials"]] == list(
            combinations(range(len(d["names"]) - 1), 3)
        )
        for a, x, b, _, _, flat, _ in d["trials"]:
            assert survey.launch(layers, x) == F(d["launch_success"][str(x)])
            g = trial(layers, a, x, b)
            dg = trial(layers, a, x, b, derivative=True)
            assert g == 2 * F(flat)
            u, v = lengths(g, dg)
            assert [u, v] == sorted([x - a, b - x])
            mean = trial(layers, a, x, b, appointment=z)
            assert mean == prediction(u, v, z)
            second = trial(layers, a, x, b, appointment=z * z) * (2 * mean - 1)
            assert second >= mean**2
            minus, plus = [
                trial(layers, a, x, b, step=1 / c, terminal=t) for t in (a, b)
            ]
            radius2 = (1 - (plus - minus) ** 2) / (4 * plus * minus)
            assert 0 < radius2 < 1
            previous, current = F(1), c
            for _ in range(1, b - a):
                previous, current = current, 2 * c * current - previous
            assert radius2 == (1 + current) / 2
            hw = mean / 7
            assert hw**2 == (minus + plus - 1) ** 2 * radius2 / (1 - radius2)
            checks.append(
                [a, x, b, *map(str, (mean, second - mean**2, hw, minus, plus, g, dg))]
            )
        result[key] = checks
    assert len(result["guide"]) == 84 and len(result["fork"]) == 35
    return result
