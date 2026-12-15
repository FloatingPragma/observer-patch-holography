"""Check the frozen prediction with a separately measured angular gain."""

import json
from math import sqrt

import numpy as np
import pytest

from ...dynamics import RATE
from . import bearings


def test_bearing_prediction_and_changed_law():
    data = bearings.run()
    json.dumps(data, allow_nan=False)
    assert len(data["rows"]) == 8
    ratio = 1-sqrt((1+1/sqrt(5))/2)
    for row in data["rows"]:
        peak = np.diff(np.asarray(row["clicks"]), axis=1).argmax()
        assert peak == row["face"] == (5 if row["drop"] == 0 else 3)
        scale = row["scale"]
        assert row["edge"]["gain"][0] < RATE*scale < row["edge"]["gain"][1]
        assert abs(row["keep"]+row["refuse"]-1) < 1e-12
        r = row["prediction"]
        assert r["ratio"][0] < ratio < r["ratio"][1]
        lo, hi = r["price"]
        assert .116 < lo < RATE*ratio < hi < .1186
        for a, b in (row["clock"], row["work"]["work"], row["fit"]["price"]):
            assert a < scale*RATE*ratio < b
            assert max(a, scale*lo) <= min(b, scale*hi)
            if scale == .5:
                assert b < lo-.05


def test_dark_or_tied_bearings():
    for pairs in ([[0, 0]]*12, [[0, 100000000]]*12,
                  [[0, 100000000]]+[[0, 0]]*11):
        with pytest.raises(ValueError, match="peak or runner-up"):
            bearings.forecast(0, pairs)
