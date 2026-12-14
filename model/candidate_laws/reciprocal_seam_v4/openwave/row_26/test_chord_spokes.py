"""Audit the mixed return with independent exact flux propagation and controls."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import sqrt

import numpy as np

from . import chord_spokes as s


def exact(chart, mirrors):
    # E evolves on the edges, without a potential array.
    e = defaultdict(F, chart.curl[s.w.CORE])
    flux = defaultdict(F)
    out = []
    for _ in range(4):
        for f, row in enumerate(chart.curl):
            drive = sum(sign * e.get(k, 0) for k, sign in row.items())
            if drive:
                flux[f] -= F(drive, 3)
        for f, v in flux.items():
            shift = v / (3 * chart.areas[f]) + v * (f in mirrors)
            for k, sign in chart.curl[f].items():
                e[k] += shift * sign
        out.append(flux[s.w.CORE])
    return out


def test_replay():
    d = s.read()
    assert d == json.loads(s.OUT.read_bytes())
    assert len(d["pairs"]) == 45 and d["observer"] == 482
    assert all(x["counts"] == [2, 2, 4] for x in d["pairs"])
    row, control = d["pairs"][0], d["substitution"]
    assert row["first"] == ["1/9", "4/9", "232/9477"]
    assert control["counts"] == [2, 2, 3] and control["first"] == ["1/9", "4/9", "4/27"]
    minimum = min(F(x["first"][-1]) for x in d["pairs"])
    assert minimum == F(2, 3159)
    assert 40 * 1e-8 < 1e-5 < float(minimum) - 40 * 1e-8
    chart = s.w.chart()
    blank = exact(chart, ())
    for trial in (row, control):
        a, b = trial["faces"]
        p, q, pq = (exact(chart, m) for m in ((a,), (b,), (a, b)))
        cross = [x - y - z + w for x, y, z, w in zip(pq, p, q, blank, strict=True)]
        i = trial["counts"][2] - 1
        assert not any(cross[:i])
        assert cross[i] == F(trial["first"][2])


def test_finite_margin_and_binned_counterexample():
    # For ten unit directions some pair has dot product >= 1/6.
    h = F(1, 6)
    assert (1 - h) * 2 * 10 == 100 * (F(1, 3) - h)
    # Even two extreme spoke errors leave an obstruction at 0.2 per duration.
    assert F(11, 10) ** 2 * (F(1, 5) ** 2 + F(5, 3) * F(11, 10) ** 2) < F(8, 5) ** 2
    # Ten icosahedral directions in flat space fit the much wider ceiling bins.
    phi = (1 + sqrt(5)) / 2
    v = [
        np.roll([0, a, phi * b], k)
        for k in range(3)
        for a, b in product((-1, 1), repeat=2)
    ]
    points = [x / np.linalg.norm(x) for x in v[:10]]
    for a, b in combinations(points, 2):
        assert 3 < 2 + np.linalg.norm(a - b) <= 4 + 1e-14
    # Same radial interval, half-unit crossing to the first station.
    y = points[0]
    replacement = (7 * y + np.sqrt(15) * np.array([1, 0, 0])) / 8
    assert abs(np.linalg.norm(replacement) - 1) < 1e-14
    assert 2 < 2 + np.linalg.norm(replacement - y) <= 3
