"""Stationary clock counterexample, one-step predictions and the timing control."""

import json
from itertools import product
from math import dist

import numpy as np

from . import corner


def test_receipts():
    result = corner.report()
    assert result == json.loads((corner.HERE / "corner.json").read_bytes())
    assert result["ties"] == 88
    for k, start, delays in [
        ("b15", 16, [0, 0, 2, 1, 14, 6, 7]),
        ("b109", 110, [2, 1, 0, 0, 14, 6, 7]),
        ("reply", 174, [14, 14, 14, 14, 0, 20, 21]),
    ]:
        assert result[k]["delay"] == delays
        assert result[k]["first"] == [v + start for v in delays]
    assert result["corner"]["sources"] == [1439]
    assert result["corner"]["first"] == [2, 3]
    assert result["reverse"]["sources"] == [156, 159]
    assert result["reverse"]["first"] == [0, 3]
    trials = corner.load()
    for name, t, e in [("corner", 2, 0), ("reverse", 3, 1)]:
        row = trials[name]
        ref = trials["base"]
        for a, b in [("lo", "hi"), ("hi", "lo")]:
            np.testing.assert_array_equal(ref[a][: t - 1], row[a][: t - 1])
            assert row[a][t - 1, e] == ref[b][t - 1, e] != ref[a][t - 1, e]
        # Common order strictly before the reversal.
        for k in ("partners", "words"):
            np.testing.assert_array_equal(ref[k][: t - 1], row[k][: t - 1])


def test_extension_and_cross():
    measured = json.loads((corner.HERE / "corner.json").read_bytes())
    a, s, t = [measured[k]["delay"] for k in ("reply", "b15", "b109")]
    for x, y in product([0, 1], [2, 3]):
        assert a[x] + s[5] == a[5] == a[y] + t[5]
        assert a[5] + 1 == a[6]
        # Either order on a common minimizing leg would require a zero delay.
        assert a[y] - a[x] < s[y]
        assert a[x] - a[y] < t[x]


def test_small_error_control():
    # Allowing 0.081 time units suffices on just the seven test locations.
    measured = json.loads((corner.HERE / "corner.json").read_bytes())
    xy = [(14, -1.5), (14, -0.5), (14, 1.5), (14, 0.5), (0, 0), (20, 0), (21, 0)]
    errors = []
    for key, src in [("b15", [0, 1]), ("b109", [2, 3]), ("reply", [4])]:
        want = measured[key]["delay"]
        for i, x in enumerate(xy):
            errors.append(abs(min(dist(x, xy[j]) for j in src) - want[i]))
    assert dist(xy[5], xy[6]) == 1
    assert 0.08 < max(errors) < 0.081
    # Make the other emitter on the reverse test no nearer to P than R.
    assert dist((21, 1), xy[5]) > 1
