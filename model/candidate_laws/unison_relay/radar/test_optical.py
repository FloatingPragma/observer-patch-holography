"""Checks tying the angular comparison to the deliveries and the clock bound."""

import json
from math import sqrt
import numpy as np
from ..echo.test_echo import compare
from . import optical as op, runs


def test_all_directions():
    r = op.report()
    compare(r, json.loads((runs.HERE / "optical.json").read_bytes()))
    assert [row["lag"] for row in r["rows"]] == [0, 1, 1, 2, None, 2, 2, 3, 3]
    assert sum(row["n"] for row in r["rows"] if row["lag"]) == 600
    assert r["centre_period_floor"] > r["controls"]["max_ratio"]
    assert r["controls"]["runs"] == 327
    assert r["controls"]["minimum"] > 36
    assert [e["front"] for e in r["echoes"]] == [1, 2, 3]
    assert r["example"]["radial_optical"] > 1
    for tag in ("equal_clocks", "star"):
        assert np.all(np.diff([y["volume"] for y in r["example"][tag]]) < 0)


def test_optical_interval():
    x0 = (sqrt(5) - 1) / 2
    assert abs(op.factor(144, x0) - 2 * op.factor(60, x0)) < 1e-12
    for x in np.linspace(x0, 1, 101)[1:]:
        lower, upper = 2 / op.factor(144, x), 1 / op.factor(60, x)
        assert lower < upper
        for theta, d in [
            (36, 1),
            (60, 1),
            (72, 2),
            (108, 2),
            (120, 2),
            (144, 3),
            (180, 3),
        ]:
            assert lower * op.factor(theta, x) >= d - 1 - 1e-12
            assert upper * op.factor(theta, x) <= d + 1e-12
        b = sqrt(1 - x * x)
        q = 1 / (2 * b + sqrt(b * b + 3))
        assert 1 + q * (1 - b) > 35 / 33
        assert abs(1 - 4 * b * q - 3 * x * x * q * q) < 1e-12
