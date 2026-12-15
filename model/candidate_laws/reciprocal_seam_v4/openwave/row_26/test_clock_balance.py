"""Independent controls on units, travel time and pressure in the echo experiment."""

import json
import numpy as np
from . import clock_balance as c


def test_time_variation_rejected():
    raw = json.loads(c.OUT.read_bytes())
    for expected, row in zip(raw["records"], c.report()["records"], strict=True):
        for key in ("fine", "coarse", "extrapolated"):
            np.testing.assert_allclose(
                list(expected[key].values()), list(row[key].values()), atol=1e-7, rtol=0
            )
        v = row["extrapolated"]
        target = {"quiet": 0, "time_only": 0, "lapse_and_volume": 1, "reversed": -1}[
            row["control"]
        ]
        assert abs(v["force_r2"] - target) < 4e-5
        if row["control"] == "time_only":
            assert abs(v["outgoing_only"] - 1) < 4e-5
        if row["control"] == "reversed":
            assert abs(v["spatial"] - 1) < 4e-5
            assert abs(row["radius"] * v["pressure_check"] + 2) < 5e-5


def test_opposite_clock_gains_and_raw_times():
    a = c.trial(0.375, 0.002, "lapse_and_volume")
    b = c.trial(0.375, 0.002, "lapse_and_volume", scales=(3.9, 0.023))
    np.testing.assert_allclose(list(a.values()), list(b.values()), atol=3e-9, rtol=0)
    saved = json.loads(c.OUT.read_bytes())["raw_example"]
    for d, values in saved.items():
        np.testing.assert_allclose(
            c.intervals(0.25, 0.001, "time_only", float(d)), values, atol=1e-13, rtol=0
        )
    # A relative gain drift at Y proportional to h times drive imitates
    # the entire unit inward signal in the unchanged control.
    r, h, step = 0.25, 0.002, 1e-4
    gain = 1 / (r * r * (1 - r * r))
    lo, hi = [
        c.intervals(r, h, "quiet", d, y_scale=np.exp(d * h * gain))
        for d in (-step, step)
    ]
    assert abs(c.infer(r, h, lo, hi, step)["force_r2"] - 1) < 1e-8


def test_no_single_clock():
    # N -> N exp(w), F -> F exp(-2w) with w(X)=0 fixes every
    # radial endpoint on X. Y alone senses the new lapse.
    for r in c.RADII:
        h = 0.001
        step = 0.0001
        blank = c.intervals(r, h, "quiet", 0)
        lo, hi = blank.copy(), blank.copy()
        lo[1] *= np.exp(-step * h)
        hi[1] *= np.exp(step * h)
        assert abs(c.infer(r, h, lo, hi, step)["force_r2"] - r * r * (1 - r * r)) < 1e-9
