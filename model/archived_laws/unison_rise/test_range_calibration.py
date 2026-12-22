"""Marker conventions, angular controls and a pre-trip-only replay."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import range_calibration as rc


def test_local_direction_and_input_boundary():
    for n in (5, 6):
        rays = 2 * np.pi * np.arange(n) / n
        for theta in (-2.4, 0.0, 0.9):
            ages = 100 - 2 * np.cos(rays - theta)
            direction, contrast = rc.bearing(list(range(n)), ages)
            np.testing.assert_allclose([direction, contrast], [theta, 2], atol=1e-13)
    with pytest.raises(ValueError, match="pre-trip"):
        rc.before({}, dict(rate=np.zeros((174, 2, 4))))
    with pytest.raises(ValueError, match="unresolved"):
        rc._peak(np.zeros(77))


def test_reach_holdout():
    result = rc.audit()
    saved = json.loads(Path(rc.__file__).with_suffix(".json").read_text())
    assert result["receipts"] == saved["receipts"]
    pre = result["before"]
    later = result["later"]
    assert pre["last_needed"] == 148 < result["pre_trip_end"] == 173
    assert len(pre["markers"]) == 641
    np.testing.assert_allclose(pre["markers"], saved["before"]["markers"], atol=1e-7)
    assert pre["changed_thresholds"] == dict(low=0, high=0)
    assert later["marks"] == saved["later"]["marks"]
    assert later["leg_counts"] == [[3, 3]] * 5
    assert later["discrepancy_integer_rms"] == 0
    assert 0.775 < later["discrepancy_count_rms"] < 0.776
    assert later["held_other_crest_rms"] < 1.0 < 11 < later["held_fixed_rms"]
    assert later["earlier_sha256"] == saved["later"]["earlier_sha256"]
    reference = json.loads(
        Path(rc.neighbours.__file__).with_suffix(".json").read_text()
    )["trips"]
    radial = pre["radial"]
    np.testing.assert_allclose(
        radial["neighbours_scale"], reference["radial"]["angle"], atol=1e-12
    )
    lo, hi = radial["angle_interval_step_only"]
    assert lo < radial["angle"] < hi < later["earlier"][0]["chart"]
    assert later["operational_angles"][0][0] < lo
    assert np.ptp([r["age"] for r in pre["rotations"]]) < 0.001
    assert np.ptp([r["midpoint_angle"] for r in pre["rotations"]]) > 0.17
    for region in ("all", "near", "far"):
        v = pre["bearings"][region]
        assert (
            v["rms_degrees"]
            < 1.3
            < 8
            < v["graph_rms_degrees"]
            < v["shifted_rms_degrees"]
        )
        assert v["min_strength"] > 1 and v["graph_unresolved"] == 0
    assert pre["angular"]["far_angle_rms"] < 0.24 < 6 < pre["angular"]["far_chord_rms"]
    for method in ("by_area", "by_address"):
        measured = pre["growth"][method]
        assert np.all(np.diff(measured["measured_fraction"]) >= 0)
        errors = measured["held_rms"]
        assert (
            errors["near_cap"] < 0.013 < 0.10 < errors["flat_disk"] < errors["linear"]
        )
