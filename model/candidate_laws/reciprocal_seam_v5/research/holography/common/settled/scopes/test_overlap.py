"""Independent exact checks of the three-rim determinant and null."""

import json
from fractions import Fraction as F
from itertools import product
from math import exp

from ..journey.test_readings import assert_same
from . import overlap as o


def test_three_calibrations():
    data = o.run()
    assert_same(data, json.loads((o.HERE / "overlap.json").read_text()))
    exchange = data["exchange_baseline"]
    fair = data["fair_baseline"]
    assert max(t[0] for t in exchange["t"]) < 1 < min(t[2] for t in exchange["t"])
    assert fair["t"][0][2] < fair["t"][1][0] < fair["t"][1][2] < fair["t"][2][0]
    assert all(lo < 0 < hi for lo, _, hi in exchange["outer_prediction_minus_middle"])
    assert all(
        0 < lo < mid < hi for lo, mid, hi in fair["outer_prediction_minus_middle"]
    )
    # Includes all repeated sign and clock axes, conditional on the observed calibration.
    assert (
        108 * exp(-24)
        + 144 * exp(-o.N * 0.000093**2 / (2 * (12 + 0.000093)))
        + 72 * o.N * exp(-65) / 65
        < 1e-8
    )
    for row in data["counts"]:
        for clock in row["returns"]:
            for responses in clock:
                assert all(0 <= t <= miss for t, miss in responses)


def test_affine_equations_exact():
    a, b, c = [F(r) ** 2 for r in o.RIMS]
    for y in map(F, o.DEPTHS):
        assert c < y < a * F(81, 49)
        for same in (True, False):

            def ordinate(x, y=y, same=same):
                d = 1 - x if same else F(1)
                return d / (d + x - y) ** 2

            v = [ordinate(x) for x in (a, b, c)]
            diff = ((c - b) * v[0] + (b - a) * v[2]) / (c - a) - v[1]
            if same:
                assert diff == 0
                beta = (v[0] - v[2]) / (c - a)
                f = 1 / (v[0] - beta * (y - a))
                assert f == 1 - y and beta * f == 1 / (1 - y)
            else:
                assert diff > 0


def test_enclosure_contains_vertices():
    data = json.loads((o.HERE / "overlap.json").read_text())
    for j, key in enumerate(("exchange_baseline", "fair_baseline")):
        ranges = [o.parameters(row, j, 1) for row in data["counts"]]
        for y, limits in zip(
            o.DEPTHS, data[key]["outer_prediction_minus_middle"], strict=True
        ):
            for corner in product("ab", repeat=6):
                params = [
                    float(getattr(x, k))
                    for x, k in zip(sum(ranges, ()), corner, strict=True)
                ]
                x = params[::2]
                z = [
                    d / (y0 + d - y) ** 2 for y0, d in zip(x, params[1::2], strict=True)
                ]
                val = z[0] - z[1] + (x[1] - x[0]) / (x[2] - x[0]) * (z[2] - z[0])
                assert limits[0] <= val <= limits[-1]
