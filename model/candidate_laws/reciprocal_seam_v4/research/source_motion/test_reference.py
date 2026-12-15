"""Tests of single-charge recoil from a stationary reference and a second instrument."""

from math import hypot

import numpy as np
import pytest

from ..native_pairs import clocks
from . import delivery, forecast, guide, motion, reference, twist


@pytest.mark.parametrize("f", motion.FIELDS)
def test_injection(f):
    r = reference.localized(f)
    assert .12 < r["total"] < .13
    assert .77 < r["net"][0] < .81
    assert abs(sum(r["net"])-1) < 1e-10
    assert r["local"]["weighted_refusal"] > .14
    assert r["local"]["added"] > r["uniform"]["added"]+.2
    assert abs(r["uniform"]["added"]-guide.prepare(f)[1]["contact"]["energy"]) < 1e-10
    cost = r["local"]["reference"]
    assert cost["leakage"] < 2e-8
    assert abs(cost["work"]-cost["minimum"]) < 1e-9
    assert reference.ramp(f, 256)[1]["leakage"] > .001


def test_two_shifts_predict_the_twist():
    data = reference.sample()
    assert data["rates"] == 128
    for row in data["rows"]:
        m = reference.localized(row["field"])["uniform"]["added"]
        assert row["rest"][0] < m < row["rest"][1]
        for j, r in enumerate(row["readings"]):
            e = hypot(m, np.sqrt(2+2*j)*guide.GAIN)
            assert r["kinetic"][0] < e-m < r["kinetic"][1]
    result = twist.sample(forecast.forecast(data, clocks.sample()["angle"]))
    assert result["rates"] == 128 and len(result["rows"]) == 4
    for r in result["rows"]:
        lo, hi = r["predicted"]
        a, b = r["measured"]
        assert lo < a < b < hi and hi-lo < 1e-7
        assert r["audit"]["leakage"] < 2e-8
        assert r["audit"]["accepted"] > .5
    with pytest.raises(ValueError):
        reference.recoil((.2, .5), (.7, .8))


def test_ordinary_arm_needs_its_own_booking():
    rows = delivery.audit()
    assert max(r["isolation"] for r in rows) < 1e-12
    assert min(r["extra"] for r in rows) > .22
    assert rows[-1]["ordinary"] > .997 and rows[-1]["armed"] < .433
