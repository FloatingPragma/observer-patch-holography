"""Small receiver tests and replay of the paired, archived crest comparison."""

import json

import numpy as np
import pytest

from ...chime.sphere import sphere
from . import crests


def test_relay_uses_next_commit_only():
    home = 15
    meter = crests.Mirror(home)
    i, j = crests.RELAYS[home]
    for value in [0, -500, 50, 150]:
        rate = np.zeros(642)
        rate[i] = value
        meter.commit_rate(rate)
        assert meter.trigger is None
    rate[i] = 140
    meter.commit_rate(rate)
    assert meter.trigger == 5
    assert meter.launches[-2:] == ((6, i, crests.BACK), (6, j, -crests.BACK))
    before = meter.launches
    for value in [220, 500, -500]:
        rate[i] = value
        meter.commit_rate(rate)
    assert meter.launches == before


def test_unfinished_or_weak_return():
    assert crests.timing([10, 120, 80, 1000], 0, 128) is None
    assert crests.first_after([10, 1200, 80, 60], 2) is None
    assert crests.first_after([10, 1200, 80, 600, 90], 2) == 4


def test_scores_resist_missing_held_echo():
    rows = [
        dict(home=15, travel=8.0, angles=dict(midpoint=0.25), status="resolved"),
        dict(home=62, status="no return"),
    ]
    assert crests.compare(rows, 16.0)["held_resolved"] == 0
    rows[0]["status"] = "no reply"
    assert crests.compare(rows, 16.0) is None


def test_replay_reported_markers_and_direction():
    receipt = json.loads(crests.RESULT.read_text())
    mesh = sphere(3).tolist()
    reports = []
    for home, live in zip(crests.RELAYS, receipt["live"], strict=True):
        row = crests.analyze(mesh, home, live, receipt["disabled"], receipt["silent"])
        reports.append(row)
        assert row["status"] == "resolved"
        assert row["outbound"]["observed_by"] == row["reply_after"]
        assert row["elapsed"] == pytest.approx(row["travel"] + row["processing"])
        assert row["reciprocity"]["max_error"] < 1e-10
        assert row["reciprocity"]["reversed_error"] > 1e-4
    scores = crests.compare(reports, receipt["scores"]["prior_scale"])
    assert scores["rms"] == pytest.approx(receipt["scores"]["rms"])
    assert scores["rms"]["midpoint"] < scores["rms"]["fixed"]
