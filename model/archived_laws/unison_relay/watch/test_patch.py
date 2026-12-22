"""Verify the chart witnesses, reciprocal lags and optical comparison."""

from math import asin, cos, pi, sin, sqrt
import json

from flint import ctx
import numpy as np
import pytest

from . import patch


def test_delivered_comparison():
    result = patch.report()
    assert result == json.loads((patch.HERE / "patch.json").read_bytes())
    assert result["route_counts"] == [144, 144]
    assert len(result["launches"]) == 4
    for row in result["launches"][:2]:
        assert row["lag"] == 3 and row["half_difference"][:3] == [0, 0, 0]
        assert -0.004724 < row["half_difference"][3] < -0.004723
    for row in result["launches"][2:]:
        assert row["lag"] == 1 and row["half_difference"][0] == 0
        assert -0.13286 < row["half_difference"][1] < -0.13285
    assert result["max_error_times_1e15"][1] < 7
    assert result["gram_tolerance_1e_12"]["distance_floor"][0] > 0.80947952205
    assert result["round"]["loss_floor_unit_lapse"][0] > 0.22254626903
    assert result["unrestricted_radar_locations"]["distance_floor"][0] > 0.64758
    assert result["common_delay"]["distance_floor"][0] > 0.69383959033
    assert result["centre_control"]["distance_floor"][0] > 1.52


def test_closed_support_witnesses():
    gram = np.array(json.loads(patch.CHART.read_bytes())["gram"])

    def dot(a, b):
        return gram[np.ix_(a, b)].sum()/sqrt(
            gram[np.ix_(a, a)].sum()*gram[np.ix_(b, b)].sum()
        )

    c = 1/sqrt(5)
    maximum = c*sqrt(2/(1+c))
    for a, b in (([2], [6, 10]), ([2, 3], [6])):
        assert dot(a, b) == pytest.approx(maximum, abs=1e-13)
    assert dot([2, 3, 4], [6, 7, 10]) == pytest.approx(-1/3, abs=1e-13)
    assert dot([0, 1], [2, 4]) == pytest.approx(cos(4*pi/5), abs=1e-13)
    assert dot([2], [6]) < maximum
    # A changed chart or a changed first arrival invalidates this witness.
    gram[3, 10] += 0.01
    with ctx.workprec(128), pytest.raises(ValueError, match="nonround"):
        patch.check(gram, {11: [3, 4, 2], 8: [10, 7, 6]},
                    {0: [0, 1], 10: [2, 4], 7: [1, 8]})
    with pytest.raises(ValueError, match="different return bin"):
        patch.onsets(np.array([0, 0, 0.0001, 0.001]))


def test_cap_ratio_and_latency_control():
    # The argument in PATCH.md is uniform. These are direct numerical checks.
    alpha = np.arccos(sqrt((5-sqrt(5))/10))
    beta = 4*pi/5
    for x in (0.01, 0.3, 0.6181, sqrt(3)/2, 1.0):
        ratio = asin(x*sin(alpha/2))/asin(x*sin(beta/2))
        assert ratio >= alpha/beta - 1e-14
    # Same bins with faster propagation and a detection lag. Losing immediate
    # visibility can invalidate the floor even when all sample lags agree.
    optical = json.loads(patch.OPTICAL.read_bytes())
    for row in optical["rows"]:
        if row["lag"]:
            theta = row["angle"]*pi/180
            assert np.ceil(theta*0.70 + 0.25) == row["lag"]
    assert 0.69384 < alpha*0.70 < 0.809
