"""Cross-check first arrivals, clock calibration, and the distance obstruction."""

from fractions import Fraction
from itertools import product, combinations
import json
from pathlib import Path
import numpy as np
from flint import fmpq as Q
import pytest
from . import ray_trial, ray_bounds, rays, single

RESULTS = json.loads(Path(__file__).with_name("rays.json").read_text())


@pytest.mark.parametrize("record", RESULTS, ids=lambda r: str(r["seed"]))
def test_launch(record):
    fresh = ray_trial.experiment(record["level"], record["seed"] == 14130414)
    if fresh != record:
        pytest.fail("A Hinge Votes trajectory, detector result or bound changed")
    for run in fresh["runs"]:
        assert min(run["minimum_bins"]) > 0
        assert run["coarse_arm"] == run["route"]
        assert min(run["word_changes"]) > 6


def test_observers():
    for record in RESULTS:
        readings = [r["positions"] for r in record["runs"]]
        h = 2 if record["level"] == 3 else 4
        upper, lower = ray_bounds.bounds(readings)
        assert upper == [h] * 3 and list(lower.values()) == [2 * h] * 3
        assert ray_bounds.saturated(readings)
        assert ray_bounds.margin(upper, lower) == 3 * h * h
        assert ray_bounds.margin(upper, lower, Fraction(h, 24)) > 0
        assert ray_bounds.margin(upper, lower, Fraction(h, 20)) < 0
        # A nonlinear change of units, a different origin and a different
        # scale at each home. The order obstruction uses no common rate.
        nonlinear = [
            [i * 100 + (i + 1) * v ** (i + 1) for i, v in enumerate(row)]
            for row in readings
        ]
        assert ray_bounds.saturated(nonlinear)
        # Losing one of the opposite returns invalidates the upper bound.
        partial = [row.copy() for row in readings]
        partial[1][1] = None
        with pytest.raises(ValueError, match="endpoint"):
            ray_bounds.bounds(partial, all_pairs=True)
        # A launch-dependent detector lag defeats the equality argument.
        readings[0] = [v + int(i == 3) for i, v in enumerate(readings[0])]
        assert not ray_bounds.saturated(readings)


def test_coarse_and_erased():
    for record in RESULTS:
        readings = [r["coarse"] for r in record["runs"]]
        if record["level"] == 4:
            with pytest.raises(ValueError, match="Missing alarm"):
                ray_bounds.bounds(readings)
        upper, lower = ray_bounds.bounds(readings, all_pairs=True)
        if record["level"] == 4:
            assert sorted(lower.values()) == [6, 8, 8]
            assert ray_bounds.margin(upper, lower) == 20
        assert ray_bounds.margin(upper, lower, Fraction(1, 12)) > 0
        # Remove the directional distinction from the outer clocks.
        lost = [
            [v[0]] + [Fraction(sum(v[1:]), 3)] * 3
            for v in (r["positions"] for r in record["runs"])
        ]
        assert all(row == lost[0] for row in lost)
        assert ray_bounds.margin(*ray_bounds.bounds(lost)) == 0


def test_repeated_clock_lane_cannot_impersonate_another_time():
    for a, b, turn in product((-1, 1), (-1, 1), range(3)):
        u = np.roll(np.array([2, -1, -1], dtype=object), turn)
        v = np.roll(u, 1) - np.roll(u, -1)
        first = (u + 7) * b * Q(1, 3)
        second = (u + 7) * Q(5 - 2 * a * b, 15) - v * Q(2 * b, 15)
        table = rays.templates(first, second)
        assert all(max(abs(x - y)) > 2 * single.EPS for x, y in combinations(table, 2))
    with pytest.raises(ValueError, match="Unresolved"):
        rays.detector(np.array([single.EPS], dtype=object), Q(1, 1 << 50), 16)
