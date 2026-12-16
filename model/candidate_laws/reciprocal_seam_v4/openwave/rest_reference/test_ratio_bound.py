"""Rational enclosure of the common squared-momentum test in BranchRatio.lean."""

from fractions import Fraction as F
import json
from pathlib import Path


def lower(x, y, u, v, err=F(1, 10**7)):
    x, y, u, v = map(lambda a: F(str(a)), (x, y, u, v))
    r = (x + err) / (y - err)
    s = (u - err) / (v + err)
    assert 0 < y - err and y + err < v - err and 1 < (x - err) / (y + err) and r < s
    a = (s**2 - 1) * (v - err) - (r**2 - 1) * (y + err)
    assert a > 0
    return a / (1 / (v - err) + 1 / (y - err))


def test_two_branch_discrepancy():
    panels = json.loads(Path(__file__).with_name("branch_ratio.json").read_text())[
        "panels"
    ]
    data = {(row["field"], row["q"]): (row["x"], row["y"]) for row in panels}
    for field, floor in [(-1, F(549, 10**10)), (0, F(311, 10**9))]:
        for sign in (-1, 1):
            pair1 = data[field, sign * 0.03]
            pair2 = data[field, sign * 0.06]
            assert lower(*pair1, *pair2) > floor


def test_sharp_reference_error_and_reconstruction():
    panels = json.loads(Path(__file__).with_name("branch_ratio.json").read_text())[
        "panels"
    ]
    data = {
        (row["field"], row["q"]): (F(str(row["x"])), F(str(row["y"]))) for row in panels
    }
    for field, lo, hi in [(-1, 395, 397), (0, 1933, 1936)]:
        for side in (-1, 1):
            x, y = data[field, side * 0.03]
            u, v = data[field, side * 0.06]
            threshold = (u * y - x * v) / (x + y + u + v)
            assert lo < threshold * 10**9 < hi
            assert 2 * threshold < min(x - y, u - v, v - y)
            assert (x + threshold) * (v + threshold) == (u - threshold) * (
                y - threshold
            )
            # For errors arbitrarily close above the threshold, both
            # branches may be explained by finite unequal positive masses.
            for extra in (F(1, 10**10), F(1, 10**16)):
                e = threshold + extra
                r, s = (x + e) / (y - e), (u - e) / (v + e)
                assert r > s > 1
                m = ((s * s - 1) * (v + e) - (r * r - 1) * (y - e)) / (2 * (r - s))
                M = m * r + (r * r - 1) * (y - e) / 2
                assert M > m > 0
                for a, b in ((x + e, y - e), (u - e, v + e)):
                    assert a * a + 2 * m * a == b * b + 2 * M * b


def test_unequal_rest_control():
    # m=1, M=3. The same square in both branches gives a falling ratio.
    from math import sqrt

    def increments(square):
        x = sqrt(1 + square) - 1
        y = sqrt(9 + square) - 3
        assert abs(x * x + 2 * x - y * y - 6 * y) < 1e-13
        return x / y

    assert increments(0.25) > increments(1) > 1
