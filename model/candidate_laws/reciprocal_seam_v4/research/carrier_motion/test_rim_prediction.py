"""Only the interior receiver and the reference cut are opened."""

import json
from copy import deepcopy

import numpy as np
import pytest

from . import rim_predict as t


def test_masked_predictions_and_false_sign():
    raw = json.loads(t.DATA.read_bytes())
    pilot = t.records()
    for key in pilot["later_interior"]:
        assert (
            abs(
                raw["later_interior"][key]["nonblank_units"]
                - pilot["later_interior"][key]["nonblank_units"]
            )
            <= 1
        )
    for panel in raw["later_interior"].values():
        assert set(panel) == {"nonblank_units"}
    np.testing.assert_allclose(
        pilot["later_frequency_units"], raw["later_frequency_units"], atol=1, rtol=0
    )
    out = t.make()
    for k, a in out["opened_areas"].items():
        y = out["forecasts"][k]
        assert abs(y["predicted_area"] - a) < 1e-5
        lo, hi = y["area_deficit_interval"]
        assert lo < 205 - a < hi and hi - lo < 0.044
    assert out["forecasts"]["ash"]["ignoring_change_of_motion_nats"] < 0
    assert out["forecasts"]["ash"]["excess_nats"] > 0.0149
    # The old mean is useful only for the failed control.
    alternate = deepcopy(raw)
    alternate["reference_outside_rate"] = 0.0
    for k, v in t.decode(alternate)["forecasts"].items():
        assert v["predicted_area"] == out["forecasts"][k]["predicted_area"]


def test_unresolved_without_flight_and_with_loose_measurement():
    raw = json.loads(t.DATA.read_bytes())
    raw["nonblank_error"] = 0.03
    for name in ("ash", "oak"):
        a, b = t.decode(raw)["forecasts"][name]["area_deficit_interval"]
        assert a < 0 < b
    raw["later_frequency_units"] = [raw["scale"], 0, 0, 0, 0]
    with pytest.raises(ValueError, match="displacement"):
        t.decode(raw)
