"""A fixed-volume forecast, an independently scored area and a failed control."""

import json
from math import asin, exp, log, sqrt

from ..journey.test_readings import assert_same
from ..sky import balls
from ..skyboost import compare as b
from . import held as h
from . import window


def test_held_equator():
    raw = h.run()
    assert_same(raw, json.loads((window.HERE / "held.json").read_text()))
    slopes = raw["finite_slopes"]
    exact = (h.expected(0.5 - h.STEP) - h.expected(0.5 + h.STEP)) / (2 * h.STEP)
    assert abs(raw["infinitesimal"] - exact) < 0.001
    for name in ("predicted", "survey", "exchange"):
        low, _, high = slopes[name]
        assert low < exact < high < 0
    assert (
        slopes["at_fixed_R"][0]
        < -(h.R**2)
        < slopes["at_fixed_R"][2]
        < slopes["survey"][0]
    )
    for rec in raw["settings"]:
        q = 1 - rec["p"]
        r = rec["controller_R"]
        assert abs(balls.volume(q, asin(r)) - h.VOLUME) < 1e-11
        for key in ("predicted", "exchange", "survey"):
            assert rec[key][0] < q * r * r < rec[key][2]
        assert rec["at_fixed_R"][0] < q * h.R**2 < rec["at_fixed_R"][2]
        assert abs(sum(rec["pair"]["receiver"]) - rec["pair"]["offered_each"]) == 0
        assert all(
            sum(row) == rec["pair"]["offered_each"]
            for row in rec["pair"]["two_orders_and_losses"]
        )


def test_more_contrast_and_joint_budget():
    x = b.native(h.DEEP.code, 2)[0]
    b.close(x.conj().T @ x, h.DEEP.target.conj().T @ h.DEEP.target)
    r = h.radius(0.5 - h.STEP)
    tilt = r * sqrt(32 / 49) / sqrt(1 - r * r)
    assert sqrt(8) / 3 < tilt < 12 * sqrt(2) / 17
    fail = 2 * (6 + 72 + 4) * exp(-24)
    fail += 96 * exp(-h.SIGNS * 0.00105**2 / (2 * (12 + 0.00105)))
    fail += 48 * h.SIGNS * exp(-50) / 50
    assert fail < 1e-8
    assert abs(h.balls.weight(asin(0.75)) * log(2) - 0.06714470) < 1e-8
