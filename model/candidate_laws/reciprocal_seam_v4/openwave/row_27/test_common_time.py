"""Independent overlap limits, clock resets and an asymmetric control."""

from itertools import permutations
import json
from pathlib import Path

from . import common_time as m


def test_coverage():
    r = m.read()
    assert r == json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    _, p, _ = m.records()
    d, h = p["direct_records"], p["productive_ticks"]
    # Sum over directed pairs, with no enumeration of midpoint answers.
    expected = sum(
        max(0, min(h[j], h[i] - d[j][i]) - d[i][j] + 1)
        for i, j in permutations(range(7), 2)
    )
    assert r["peer_comparisons"] == expected == 340196
    assert r["common_inclusive"] == [3729, 6510]
    for j, (a, b) in enumerate(r["intervals"]):

        def available(t):
            return 0 <= t <= h[j] and all(
                0 <= t - d[i][j] and t + d[j][i] <= h[i] for i in range(7)
            )

        assert available(a) and available(b)
        assert not available(a - 1) and not available(b + 1)


def test_chart_transition():
    # Each origin of time is free. A true offset telescopes around a cycle.
    d = [[0, 2, 2], [2, 0, 2], [2, 2, 0]]
    _, s = m.overlap(d, [10] * 3)
    z = [5, -19, 31]
    assert m.compatible([[s[i][j] + z[j] - z[i] for j in range(3)] for i in range(3)])
    d[0][1] += 1
    assert all(d[i][j] <= d[i][k] + d[k][j] for i, j, k in permutations(range(3)))
    _, s = m.overlap(d, [10] * 3)
    assert not m.compatible(s)
    assert abs(s[0][1] + s[1][2] + s[2][0]) == m.F(1, 2)


def test_order_height_and_hidden_shift():
    from fractions import Fraction as F

    assert m.longest([[0, 1], [1, 0]], [3, 2]) == [[0, 1, 2, 3], [0, 1, 2]]
    # A nearly half-tick shift remains within both comparisons. At half
    # a tick the miss on one side becomes an extra causal relation.
    for delta in (-1, 1):
        for threshold in (1, 3728):
            d = threshold - F(1, 2)
            for step in (49, 50):
                sigma = delta * F(step, 100)
                assert min(threshold + sigma, threshold - sigma) >= d
                assert (max(threshold - 1 + sigma, threshold - 1 - sigma) < d) == (
                    step == 49
                )
