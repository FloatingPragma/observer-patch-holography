"""Test the single-cut ceiling and recompute all pooled uncertainty intervals."""

import json

import numpy as np
import pytest

from .. import clock_trial
from ..wall_balance import power
from . import history, records as r, scale


def test_action_constraint():
    result = json.loads((r.HERE / "scale.json").read_bytes())
    base = power.HERE / "fresh" / "spindle"
    key = history.FOCUS[0]
    row = power.manifest(base, power.FRESH)[key]
    info, tape, _ = clock_trial.read(base, key, row)
    inst = r.kg.instrument(info)
    peaks, bound = scale.maximum(inst)
    assert bound == pytest.approx(result["limit"])
    assert 1.0e-4 < bound < 1 / 6
    assert peaks == pytest.approx(result["peaks"])
    for j in (0, 3):
        _, M, _ = scale.vac.detector(r.drive.scales(inst), j, inst["alpha"][j], 1)
        assert min(np.linalg.eigvalsh(np.eye(3) - bound * M)) >= -1.0e-11
    assert min(np.linalg.eigvalsh(np.eye(3) - bound * 1.001 * M)) < 0
    fresh = scale.add([history.read(info, tape, scale=bound)])
    for k in scale.cap.METHODS:
        assert fresh[k] == pytest.approx(
            result["focus"][key][k], rel=1.0e-7, abs=1.0e-8
        )
    assert len(result["cases"]) == 167
    for label, expected in result["groups"].items():
        rows = [
            v
            for v in result["cases"].values()
            if (v["panel"] != "extra" if label == "combined" else v["panel"] == label)
        ]
        combined = scale.add(rows)
        for k in scale.cap.METHODS:
            assert combined[k] == pytest.approx(expected[k], rel=1.0e-9, abs=1.0e-9)
            assert combined[k]["forecast"] >= combined[k]["capacity"]
            if label == "combined" or (label == "extra" and k == "corrected"):
                assert combined[k]["lower"] > combined[k]["capacity"]


def test_two_thresholds():
    # The same measured comparison has a distinct multiple-testing allowance.
    x = dict(actual=2.0, capacity=1.0, gradient=3.0, norm=0.1, frob2=0.2)
    raw = dict(cuts=1, ordinary=x, corrected=x)
    secondary = history.bounds(raw)
    primary = history.bounds(secondary, history.PRIMARY)
    assert primary == history.bounds(raw, history.PRIMARY)
    assert primary["ordinary"]["radius"] < secondary["ordinary"]["radius"]
