"""Independent bulk shell weights, all subset decisions and compact controls."""

import json
from itertools import combinations
from math import isclose

import numpy as np
from flint import arb, ctx

from . import recalibrate as r


def saved():
    return json.loads((r.HERE / "result.json").read_text())


def test_receipt():
    data = r.evaluate()
    assert json.loads(json.dumps(data)) == saved()
    fixed = data["fixed"]
    for n in range(1, len(r.NAMES) + 1):
        for group in combinations(r.NAMES, n):
            accept = any(set(group) <= set(names) for names in fixed["witness"])
            reject = any(
                set(names) <= set(group) for names in fixed["excluded_R6_over_minimum"]
            )
            assert accept != reject


def test_constructive():
    data = saved()
    raw = json.loads((r.issue.HERE / "measured.json").read_text())
    samples = [z["s"] for z in raw["readings"] if z["case"] in data["cases"].values()]
    # Solve for independent shell weights, with the first at the centre.
    for key in ("optimum_cuts", "strict_cuts"):
        grid = np.array(data["free"][key])
        kernel = np.maximum(
            0, grid[:, None] - np.r_[0, grid[:-1]][None, :] ** 2 / grid[:, None]
        )
        masses = np.linalg.solve(kernel, np.array(samples).T)
        assert masses.min() > -1e-9
        assert np.max(abs(kernel @ masses - np.array(samples).T)) < 1e-13
        if key == "strict_cuts":
            assert masses.min() > 9e-6
        else:
            assert np.count_nonzero(abs(masses) < 1e-10) == 5
            assert isclose(grid[-1] / grid[3], 1.0110454822578565)
    assert all(min(v) > 0 for v in samples)


def test_conic_control():
    with ctx.workprec(128):
        # Two actual compact profiles at arbitrary increasing radii with signed moments.
        X = [arb(i) / 10 for i in (12, 15, 18, 30)]
        u = [z + 1 / z for z in X]
        v = [2 * z - 1 / z for z in X]
        assert r.conic_margin(u, v, arb("6e-7")) < 0
        v[-1] += arb(".01")
        assert r.conic_margin(u, v, arb("6e-7")) > 0


def test_order_control():
    _, _, _, arrivals, stops, _ = r.bridge.inputs()
    changed = [list(row) for row in arrivals]
    changed[17][2] -= 1
    for chart in (r.p.ROWS, r.POINTS):
        assert r.p.verify(arrivals, stops, chart)["events"] == 86538
        try:
            r.p.verify(changed, stops, chart)
        except ValueError:
            continue
        raise AssertionError("Altered arrival unexpectedly passed")
