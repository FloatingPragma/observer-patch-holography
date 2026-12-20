"""Geometry and witness controls for the two different timing hypotheses."""

import json
from math import acos, asinh, cos, sin

import pytest

from . import bounds as b, paths
from ..refinement import chart


def test_bound_values_and_addressed_bearings():
    result = b.report()
    facts = result["addressed"]
    assert facts["write2"] == [3, 25, 3] and facts["write3"] == [2, 23]
    m = chart.maps(paths.controls()[facts["seed"]][0])
    for edge, v, theta in [
        (43, 12, b.U),
        (43, 13, b.B),
        (43, 11, b.C),
        (3, 25, b.U),
        (3, 3, b.C),
        (2, 23, b.B),
    ]:
        assert m["angle"][edge, v] == pytest.approx(theta)
    assert min(m["angle"][78, m["edges"][105]]) == pytest.approx(b.A)
    assert (
        0.180825 < result["conditional_mean_G_times_period_squared_lower_2_6"] < 0.181
    )
    fast = result["if_same_sample_deadline"]
    assert 1.04933 < fast["mean_G_times_period_squared_lower_3_4"] < 1.05
    assert 0.67137 < fast["weighted_speed_upper_3_4"] < 0.672


def test_curvature_and_speed_directions():
    lo, hi = b.bracket()
    assert 0.58283759 < lo < hi < 0.58283760
    assert b.gap(lo) < 0 < b.gap(hi)

    def ratio(d):
        return 2 * (d(b.C) - d(b.U)) / d(b.B)

    flat = ratio(lambda t: sin(t / 2))
    assert 0.92495 < flat < 0.92496
    for r in [0.01, 0.5, 1, 100]:
        assert ratio(lambda t: asinh(r * sin(t / 2))) < flat
    prev = 0
    for rho in [lo, hi, 0.8, 0.99, 1]:
        # Independent spherical cosine rule, including the equator.
        def d(t):
            return acos(1 - rho**2 * (1 - cos(t)))

        assert (ratio(d) > 1) == (rho > lo)
        speed = (d(b.C) - d(b.B)) / d(b.A)
        assert prev < speed < 0.672
        prev = speed


def test_no_credit_for_competing_far_signal_or_loss_of_early_hit():
    repeat = json.loads((b.HERE / "repeat.json").read_bytes())
    compose = json.loads((b.HERE / "compose.json").read_bytes())
    arms = {
        (p["w"], p["e"], p["sign"]): p
        for p in repeat["addressed"]["trials"]
        if p["seed"] == b.SEED
    }
    far = next(r for r in arms[2, 3, 0]["vertices"] if r[0] == 3)
    original = far[1]
    far[1] = 6
    with pytest.raises(ValueError, match="competing"):
        b.witnesses(repeat, compose)
    far[1] = original
    middle = next(r for r in arms[0, 43, 1]["vertices"] if r[0] == 13)
    middle[3] = 4
    with pytest.raises(ValueError, match="timing"):
        b.witnesses(repeat, compose)
