"""Cross checks independent of the hidden colour words and electrical chart."""

import json
from math import sqrt

import numpy as np
import pytest

from . import sky_orient as sk
from .test_motion import same, saved


def test_replay_and_two_axes():
    report = saved("sky_orient")
    same(json.loads(json.dumps(sk.make())), report)
    assert np.linalg.matrix_rank(report["direct_gram"], tol=1e-8) == 2
    assert abs(report["direct_gram"][0][1] - sqrt(5) / 3) < 1e-10
    assert report["least_singular"] > 0.12
    for data in report["receivers"].values():
        t = np.asarray(data["transverse"])
        assert sk.peak(t @ t.T - (1.5 * np.eye(3) - 0.5)) < 1e-6
        assert sk.peak(t @ np.array(data["normal"])) < 1e-6
        assert data["max_error"] < 5e-7 and data["filtered_error"] < 3.2e-6
        assert data["delayed"] > 0.23 and data["swapped"] > 0.61


def test_unlabelled_frame_and_blind_control():
    t = saved("sky_orient_tapes")
    probes = sk.axes(t)[0][t["probes"]]
    for d in t["receivers"].values():
        # Strip native slots, observer names, case and peers.
        view = {j: d[j] for j in ("coincidences", "pilots", "records")}
        got, x = sk.infer(view, probes, t["attempts"])
        f = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
        other, y = sk.infer(view, probes @ f, t["attempts"])
        assert sk.peak(np.array(got["transverse"]) @ f - other["transverse"]) < 1e-12
        assert sk.peak(x["original"] - y["original"]) < 1e-12
        assert sk.peak(x["original"] + y["opposite"]) < 1e-6
        assert sk.peak(x["blank"]) < 5e-7
        # A different inverse never uses the triad Gram or the stock survey.
        mat = np.array(d["pilots"], float)[:, :3] - t["attempts"] / 2
        tags = d["records"]["original"]
        h = np.array([tags[j][:3] for j in sorted(tags, key=int)]) - t["attempts"] / 2
        direct = 3 * np.linalg.solve(mat.T, h.T).T
        assert sk.peak(direct - x["original"]) < 1e-6
        view["pilots"][0][3] += t["attempts"] // 100
        with pytest.raises(AssertionError):
            sk.infer(view, probes, t["attempts"])
        view["pilots"][0][3] -= t["attempts"] // 100
        view["coincidences"][2][0] += 1
        with pytest.raises(AssertionError):
            sk.infer(view, probes, t["attempts"])


def test_conditional_delay_forecasts():
    d = saved("sky_orient")["conditional_delays"]
    assert d["unit_baselines_along_slots"] == [0, 1, 5, 8]
    assert d["smallest_separation_by_slot"][1] > 0.47
    for key in ("direct", "turned"):
        a, b, c, x = np.array(d[key]).T
        assert sk.peak(x - b + (a + c) * (sqrt(5) - 1) / 2) < 1e-12
