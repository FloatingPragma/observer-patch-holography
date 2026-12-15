"""Independent launch contrast and conformal control on both marked rims."""

import json
from math import exp, hypot, pi, sin, sqrt

import numpy as np
import pytest

from ...runner import check
from . import turn_clock as t


def test_first_two_advances():
    data = t.report()
    check(data, json.loads(t.OUT.read_bytes()))
    for run in data["phases"]:
        assert run["first_write"] == [4, 2, 2, 4]
        a = pi / 4
        h = hypot(a, (6 * run["f"] + 9) / 216)
        p = (a * sin(h) / h) ** 2
        assert abs(run["p"] - p) < 1e-12
        assert 2 * p < run["c"] + 1 and sqrt(p) < 0.708
        contrast = a * sin(2 * h) / h
        for j, (n, sign) in enumerate(((4, -1), (2, -1), (2, 1), (4, 1))):
            for arm in ("plus", "minus"):
                assert np.max(np.abs(np.array(run[arm])[: n - 1, j])) < 1e-14
            value = run["contrast"][j]
            assert abs(value - sign * contrast * p ** (n - 1)) < 1e-12
            assert abs(value) > 0.1245


@pytest.mark.parametrize("r", t.RADII)
def test_fixed_events_changed_acceleration(r):
    assert t.warp(r) == 0
    high, low = [t.ring(r, a) for a in (1 / 128, -1 / 128)]
    assert abs(64 * (high["coefficient"] - low["coefficient"]) - 1) < 1e-12
    for row in (high, low):

        def radius(x):
            return x * exp(row["t"] * t.warp(x))

        def lapse(x):
            return sqrt(1 - x * x) * exp(row["t"] * t.warp(x))

        def derivative(f):
            return (f(r + 1e-6) - f(r - 1e-6)) / 2e-6

        f = lapse(r) * derivative(radius)
        d = r * r * f * f * derivative(lapse) / (lapse(r) * derivative(radius))
        assert abs(row["coefficient"] - d) < 1e-9
        assert abs(row["null_slope"] - row["B"] + row["A"]) < 1e-12
    for key in ("A", "B", "null_slope"):
        assert abs(high[key] - low[key]) < 1e-12
