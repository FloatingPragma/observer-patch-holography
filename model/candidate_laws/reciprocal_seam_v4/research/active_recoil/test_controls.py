"""Distinguish a changed addition threshold from the two-strength intercept."""

import json
from math import pi, sqrt

import numpy as np
import pytest

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..port_crossings import occupied
from . import controls


def test_turned_and_retraced_loops():
    result = controls.run()
    json.dumps(result, allow_nan=False)
    for case in result["cases"]:
        m = np.linalg.eigvalsh(occupied.guide(case["side"])[:24, :24])[0]
        twisted = case["pitch"] == pi/4
        assert abs(case["loop"]-(-1 if twisted else 1)) < 1e-11
        assert case["price"][0] < m < case["price"][1]
        assert case["price"][1]-case["price"][0] < 5e-9
        scale = sqrt((2-sqrt(2))/2) if twisted else 1.
        assert case["apparent_gain"][0] < RATE*scale < case["apparent_gain"][1]
        for s, row in zip((1., .5), case["rows"], strict=True):
            lowest = np.hypot(m, s*RATE*sqrt(2-sqrt(2))) if twisted else m
            assert abs(lowest-row["lowest"]) < 1e-11
            expected = np.hypot(m, s*RATE*scale*sqrt(2))
            assert row["angle"][0] < expected < row["angle"][1]
    with pytest.raises(ValueError):
        controls.loop([np.eye(24)]*4, pi/4)


def test_second_motion_is_invisible_to_the_guide():
    for row in controls.companion():
        expected = np.array([9., 3.])/PHASE_DENOMINATOR
        assert np.max(abs(np.array(row["sum"])-expected)) < 1e-12
        if row["t"] == 2:
            assert row["field"][0] < row["field"][1]
            assert abs(row["lag"][0]-row["lag"][1]) < 1e-5
            assert row["switch"][0] > .055 and row["switch"][1] < -.055
        if row["t"] == 1:
            assert abs(row["lag"][0]-row["lag"][1]) > .03
