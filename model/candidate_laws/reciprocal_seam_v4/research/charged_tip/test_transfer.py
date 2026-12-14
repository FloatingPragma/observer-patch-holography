"""Check the frozen prediction, motion ambiguity and the cost of the same charge."""

from math import cos, pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE
from . import flight, forecast, four, guide, meter

C = cos(pi/5)
D = 1/12
M = meter.line(RATE, D, C)


def test_frozen_predictions_and_controls():
    prediction = forecast.predict(meter.sample())
    replay = four.sample(prediction)
    for result, target in zip(replay["rows"], prediction["wires"], strict=True):
        f, t = result["field"], result["count"]
        p = result["probabilities"]
        assert abs(sum(p)-1) < 1e-12 and p[-1] > .0001
        assert result["outside"] < 1e-12
        assert result["low"] == pytest.approx(four.experiment(f, t, pair=True)["vacuum"])
        assert abs(sum(result["switches"])-result["prices"][-1][0]+
                   result["prices"][0][0]) < 1e-12
        for v, (lo, hi) in zip(p, target["intervals"], strict=True):
            assert lo < v < hi
        for control in (dict(bridge=False), dict(odd=1/36)):
            other = four.experiment(f, t, **control)
            np.testing.assert_allclose(other["probabilities"], p, atol=1e-12)
        removed = four.experiment(f, t, shift=-M)
        assert abs(p[0]-removed["probabilities"][0]) > .04
        assert abs(removed["probabilities"][0]-target["zero_shift"][0]) < .001
        direct = four.experiment(f, t, equivalent=True)
        s = four.sector(f)
        step = expm(-1j*s._generator((1,)))
        v = step @ expm(-1j*t*s._generator((0, 2))) @ step @ s.launch()
        np.testing.assert_allclose(direct["probabilities"], abs(v[four.order(s)])**2,
                                   atol=1e-12)
        assert abs(p[0]-direct["probabilities"][0]) > .2
    bad = forecast.predict(meter.sample())
    bad["wires"][0]["count"] += 1
    with pytest.raises(ValueError, match="Wrong middle"):
        four.sample(bad)


def test_arrival_only_inversion_and_scalar_ambiguity():
    r = flight.sample()
    for k, x in dict(rate=RATE, field=D, turn=C, rest=M).items():
        lo, hi = r["fit"][k]
        assert lo < x < hi
    for data in r["rows"]:
        f = data["field"]
        delta = (1+2*f/3)*D
        omega = sqrt(RATE**2+RATE*delta*C+delta**2/4)
        assert data["frequency"][0] < omega < data["frequency"][1]
        loss = RATE**2*(1-C*C)/omega**2
        expected = data["rates"][0]*(1-loss*np.sin(omega*np.array(r["times"]))**2)
        np.testing.assert_allclose(data["rates"], expected, rtol=0, atol=1e-9)
        np.testing.assert_allclose(flight.arrivals(f, offset=-M), expected, rtol=0, atol=1e-9)
    with pytest.raises(ValueError, match="No resolved loss"):
        flight.frequency([.5]*len(flight.DELAYS), .0001)
    with pytest.raises(ValueError, match="unresolved"):
        flight.solve((1, 1), (1, 1), (1, 1))


def test_precise_delivery_and_guide_comparison():
    r = guide.audit()
    d = r["delivery"]
    assert abs(d["arrival"]+d["missed"]-1) < 1e-12
    assert abs(d["arrival"]-d["intact"]-d["high"]) < 1e-12
    assert d["high"] > .03 and d["reference"] < 1e-12
    assert abs(d["exchange"]-1)+d["ordinary"] < 1e-12
    for row in r["static"]:
        assert row["dimension"] == 2
        if row["whole"]:
            assert abs(row["difference"]-M) < 1e-12
        else:
            assert abs(row["live"]-row["ordinary_min"]) < 1e-12
            assert row["difference"] < M-row["saving"] < M-1e-6
    for row in r["visits"]:
        np.testing.assert_allclose(row["spin"], d["spin"], atol=1e-12)
        if row["whole"]:
            assert row["drift"] < 1e-12
            assert abs(row["lag"]-(8*M if row["label"] == 5 else 0)) < 1e-12
        else:
            assert max(abs(np.subtract(row["rates"], row["plain"]))) > .03
    other = r["other_lift"]
    np.testing.assert_allclose(other["rates"], r["visits"][1]["rates"], atol=1e-12)
    assert abs(other["lag"]-8*M) > .005
