"""Check both sides, the failed alternatives and the declared stops."""

import json
from math import pi, sqrt

import numpy as np
import pytest

from ...dynamics import RATE
from . import plan, reader, replay


def test_frozen_wave_and_flight():
    data = replay.run()
    json.dumps(data, allow_nan=False)
    assert [r["side"] for r in data["rows"]] == [0, 1]
    ratio = 1-sqrt((1+1/sqrt(5))/2)
    for row in data["rows"]:
        prep = row["source"]
        assert abs(prep["keep"]+prep["refuse"]-1) < 1e-12
        assert .999 < prep["keep"] < .9991
        trained = row["training"]
        fit = trained["fit"]
        assert fit["pitch"] == pi/4
        assert fit["ratio"][0] < ratio < fit["ratio"][1]
        assert fit["speed"][0] < RATE < fit["speed"][1]
        assert .1149 < fit["price"][0] < RATE*ratio < fit["price"][1] < .1194
        a, b = row["donor"]["work"]
        assert fit["price"][0] < a < RATE*ratio < b < fit["price"][1]
        assert [(w["mode"], w["t"]) for w in row["waves"]] == [
            (m, t) for m in (-6, -4, -1, 1, 3, 5, 6) for t in (1, 3, 7)]
        for trial in row["waves"]:
            assert abs(trial["chord"]["pitch"]-trial["mode"]*pi/8) < 1e-14
        assert replay.deviation(row["waves"], "chord") < 0
        assert replay.deviation(row["waves"], "linear") > .88
        misaligned = row["misaligned"]
        assert misaligned["training"]["fit"]["price"][1] < .059
        assert replay.deviation(misaligned["waves"], "chord") > .17
        flight = row["flight"]
        assert trained["forecast"] == flight["arrival"] == flight["colour_arrival"] == dict(
            first=3, by=3, uncertain=[])
        for i, (trial, pred) in enumerate(zip(flight["charged"], trained["packet"],
                                               strict=True), start=1):
            assert trial["t"] == pred["t"] == i
            assert len(trial["centre"]) == len(pred["centre"]) == 32
            assert max(abs(np.subtract(trial["centre"], pred["centre"]))) < pred["radius"]
        assert i == 8
        # The arrival times coincide. The terminal laws are distinct at count five.
        assert flight["charged"][4]["centre"][4]-flight["neutral"][4]["centre"][4] > .01


def test_refusals():
    n = plan.TRIALS
    with pytest.raises(ValueError, match="periodic"):
        reader.pitch([n//2, n//2])
    with pytest.raises(ValueError, match="count"):
        reader.pitch([n+1, 0])
    with pytest.raises(ValueError, match="speed"):
        reader.speed(0)
    with pytest.raises(ValueError, match="transfer"):
        reader.infer(n//50, [n//2, n], [[0]*3]*2)
    a = dict(t=1, centre=[plan.THRESHOLD]*32, radius=.01)
    b = dict(t=2, centre=[.2]*32, radius=.01)
    assert reader.arrivals([a, b]) == dict(first=None, by=2, uncertain=[1])
