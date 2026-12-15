"""Independent count readers, two frozen predictions and deliberately incorrect inputs."""

from math import cos, sin, sqrt

import numpy as np
import pytest

from ...dynamics import RATE
from ..charged_tip import tip
from . import balance, local, prediction, push


def test_both_pulse_directions():
    for f in push.FIELDS:
        m = tip.cool(f=f)[1]["price"]
        for p in (push.ANGLE, -push.ANGLE):
            banks = push.pulse(f, p)
            assert abs(sum(z["probability"] for z in banks)-1) < 1e-12
            a, b = np.mean([r["rates"] for r in banks], axis=0)
            z, q = b-a
            e = sqrt(m*m+2*RATE**2*(1-cos(p)))
            wave = (sin(e*push.COUNTS)/e)**2
            assert abs(z-2*RATE**2*(1-cos(p))*wave) < 1e-11
            assert abs(2*q-1-2*RATE*m*sin(p)*wave) < 1e-11


def test_recoil():
    current = push.sample()
    plans = push.forecast(current)
    r = balance.sample()
    assert current["rates"] == 27 and r["rates"] == 120
    assert current["angle"][0] < push.ANGLE < current["angle"][1]
    assert current["gain"][0] < RATE < current["gain"][1]
    for f, fit, plan, measured in zip(push.FIELDS, current["rows"], plans, r["rows"], strict=True):
        assert fit["field"] == plan["field"] == measured["field"] == f
        m = tip.cool(f=f)[1]["price"]
        assert fit["inertia"][0] < m/RATE**2 < fit["inertia"][1]
        for lo, hi in (fit["rest"], measured["rest"], measured["vacancy"]):
            assert lo < m < hi
        a, b = measured["recoil"]
        lo, hi = plan["recoil"]
        assert lo < a < measured["work"][-1]["difference"] < b < hi
        x, y = measured["offset"]
        assert -1.5e-7 < x < 0 < y < 1.5e-7
        assert a < sqrt(m*m+4*RATE**2*sin(push.HOLD/2)**2)-m < b
        assert measured["work"][0]["pairs"] > .001
        assert max(x["drift"] for x in measured["work"]) < 1e-8
    assert plans[0]["recoil"][1] < plans[1]["recoil"][0]


def test_local_kick():
    forecast = prediction.predict(push.sample(), prediction.colour())
    r = local.sample(forecast)
    assert r["rates"] == 144
    for item, plan in zip(r["rows"], forecast, strict=True):
        for result, target in zip(item["records"], plan["records"], strict=True):
            assert result["outside"] < 1e-10
            assert abs(sum(result["excess"])-1) < 1e-10
            assert result["deviation"] < target["error"]+r["error"]
            delta = np.max(abs(np.subtract(result["rates"], target["rates"])))
            assert delta < target["error"]
    a, _, b, _ = [s["records"][-1]["excess"][0] for s in r["rows"]]
    idle = local.audit(0, load=False)[0]["records"][-1]["excess"][0]
    assert a < .12 and b > .53
    assert .20 < idle < .23


def test_missing_direction_or_unresolved_clock():
    with pytest.raises(ValueError, match="No direction"):
        push.dial([[50, 50]]*4, 100, .01)
    with pytest.raises(ValueError, match="forward"):
        push.invert(np.zeros((2, 2, 2)), 100, .01, (0, 0), (1, 1))
    with pytest.raises(ValueError, match="single line"):
        balance.line([[50]*4]*len(push.WAITS), 100, .01)
