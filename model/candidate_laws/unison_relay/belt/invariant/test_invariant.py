"""Recheck all deliveries, the nuisance phase, and the surviving rate branches."""

import json
from math import pi, sqrt
import numpy as np
from flint import arb, ctx
from ... import trace
from ...echo.test_echo import compare
from . import read, runs


def test_settled():
    data = read.report()
    compare(data, json.loads((runs.HERE / "read.json").read_bytes()))
    assert (data["arms"], data["writes"], data["seals"]) == (188, 7144, 3760)
    assert len(data["thresholds"]) == 18
    assert all(abs(x - 0.5) < 1e-12 for x in data["electric_increment"].values())
    a, b = data["raw_even"]
    assert 0.01516 < a < 0.015247 < b < 0.01530
    assert 0.89 < data["gate10"][0] < 0.9 < data["gate10"][1]
    for row in data["rates"]:
        assert row["gate9"][0] < 0.8 < row["gate9"][1]
        branches = row["ninth_only"]
        assert len(branches) == 3
        for rate, (lo, hi) in zip((0.25, 1, 1.75), branches, strict=True):
            assert lo < rate < hi
        (tight,) = row["joint"]
        (relaxed,) = row["relaxed"]
        assert 0.9999 < tight[0] < 1 < tight[1] < 1.00014
        assert 0.997 < relaxed[0] < 0.999 < 1.001 < relaxed[1] < 1.003
    lo, hi = data["clock_even"]["joint"]
    assert -0.00022 < lo < 0 < hi < 0.000075
    lo, hi = data["clock_even"]["relaxed"]
    assert -0.0051 < lo < -0.001 < 0.001 < hi < 0.005


def test_independent_detector():
    # Full five-level traversal from the delivered contact words and contrasts.
    # Verify every pre-read record within a setting before reusing this calculation.
    result = json.loads((runs.HERE / "read.json").read_bytes())
    table = {
        (r["gate"], r["q"], r["reversed"], r["phase"]): r for r in result["thresholds"]
    }
    seen = {}
    for (key, g, q, rev, j, k), (name, arm) in zip(
        runs.inventory(), runs.load(), strict=True
    ):
        assert key == name
        i, t, h = arm
        assert len(h) == 38
        if k == 1:
            p = trace.probabilities((i, t, np.zeros_like(h)), j, origin=16)[g - 1, 11]
            record = table[g, q, rev, j]
            assert abs(record["predicted"] - p) < 1e-11
            assert record["lower"] < p < record["upper"]
        if (g, q, rev) in seen:
            a, b, c = seen[g, q, rev]
            assert i["initial_loads"] == a["initial_loads"]
            for channel in t:
                np.testing.assert_array_equal(t[channel][:g], b[channel][:g])
            np.testing.assert_array_equal(h[: g - 1], c[: g - 1])
        else:
            seen[g, q, rev] = arm
    assert len(seen) == 9
    for q in (-1, 1):
        for j in (0, 2):
            r = table[9, q, False, j]
            neutral = table[9, 0, True, j]
            assert r["lower"] == neutral["lower"] and r["upper"] == neutral["upper"]


def test_calibration_controls():
    with ctx.workprec(128):
        for g in (5, 9, 10):
            for phase in (-9, 0.3, 14):
                for rate in (0.1, 0.75, 1.0, 1.03, 1.9):
                    pair = sum(
                        read.clock.profile(g, arb(phase), j, arb(rate)) for j in (0, 2)
                    )
                    assert pair.overlaps(read.rate_sum(g, arb(rate)))
        # Resolve a hypothetical 1% rate change with the same tolerances.
        # This is a check of the decoder and supplies no simulated observations.
        for r in (0.99, 1.01):
            intervals = {}
            for g in (5, 9):
                expected = 0.8 + 0.2 * np.cos((1 + (g - 1) * r) * pi / 6)
                epsilon = 2 ** (-5 if g == 5 else -13)
                intervals[g] = (expected - epsilon, expected + epsilon)
            ((a, b),) = read.cover(intervals, read.PAD)
            assert a < r < b and not a <= 1 <= b
        # The second gate checks the duration branch at its calibrated position.
        assert abs(float(read.rate_sum(5, arb(1))) - (0.8 - 0.1 * sqrt(3))) < 1e-13
