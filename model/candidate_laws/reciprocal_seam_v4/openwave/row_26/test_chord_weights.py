"""A sign test from two repeats and a control with uneven contact positions."""

from fractions import Fraction as F
import json
from math import log, sqrt
from pathlib import Path


def test_two_stationary_directions():
    root = Path(__file__).parent
    source = json.loads((root / "live_source.json").read_text())
    record = json.loads((root / "first_replies.json").read_text())
    settings = [(2, 0), (2, 1), (1, 2), (2, 1), (2, 0)]
    bank = [(side, w) for pair in settings for side, w in enumerate(pair) if w]
    assert tuple(sum(p) for p in zip(*settings, strict=True)) == (9, 4)

    def compare(key):
        # Station by age. Measure 290 and 483 across their first active visit.
        repeats = source["trials"][key]["repeats"]
        xy = [3 - 4 * F(repeats[j][0], source["unit"]) for j in (0, 2)]
        case = record["cases"][key]
        for (side, _), row in zip(bank, case["conditional"], strict=True):
            assert abs(F(sum(row[6:]), record["scale"]) - xy[side]) < F(1, 10**9)
        assert abs(9 * xy[0] + 4 * xy[1] - F(case["total"], record["scale"])) < F(
            4, 10**9
        )
        return xy

    ref, harmonic, uniform = keys = ("reference", "second_harmonic", "uniform")
    base, h, u = map(compare, keys)
    assert base[0] == base[1] < u[0] == u[1]
    dx, dy = [(4 * b + c) / 5 - a for a, b, c in zip(base, h, u, strict=True)]
    # Each difference has error at most 8 epsilon, including mixing the probes.
    err = 8 * F(3, 10000)
    dp = (9 * dx + 4 * dy) / 13
    assert dx + err < 0 < dx + dy - 2 * err and dp + err < 0
    assert dx + dy > F("0.00843") and F("0.55007") * dp < F("-0.00267")

    # Independently differentiate the eight setting-conditioned histograms.
    def row(k, j):
        return [v / record["scale"] for v in record["cases"][k]["conditional"][j]]

    slope = 0
    for j, (_, w) in enumerate(bank):
        for a, b, c in zip(row(ref, j), row(harmonic, j), row(uniform, j), strict=True):
            slope -= w * ((4 * b + c) / 5 - a) * (1 + log(a)) / 13
    assert abs(slope - 0.5500725326 * dp) < 4e-9


def test_uneven_midpoints_and_required_gain():
    # Constructed stations in a flat unit ball. Verify all four midpoints.
    q = [F(1), F(1, 3), F(1, 6), F(1, 8)]
    u, v, w, z = [sqrt(1 - p) for p in q]
    middle = 0.9
    left, right = 2 * v - middle, 2 * w - middle
    sites = [2 * u - left, left, middle, right, 2 * z - right]
    assert -1 < sites[0] < sites[-1] < 1
    for j, expected in enumerate(q):
        a, b = sites[j : j + 2]
        assert a < b and abs(1 - ((a + b) / 2) ** 2 - expected) < 1e-14
    assert (q[0] + q[3]) / (q[1] + q[2]) == F(9, 4)
    assert (v + w - u - z) / (z - u) > F(5, 9)
    # Symmetric placement at ±3/4, ±1/4 needs additional outer conversion.
    assert F(9, 4) * F(15, 7) == F(135, 28)
