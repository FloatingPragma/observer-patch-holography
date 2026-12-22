"""Audit the local source and age decisions before comparing Collider receipts."""

import json
import shutil

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import geometry, receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    bearings, beacon_replay, impulse, single,
)


def test_ties_and_unlabelled_cuts():
    rng = np.random.default_rng(42)
    bank = rng.normal(size=(80, 5, 3))
    trace = -1.e4*bank[8:40, 2]
    fit = bearings.late(bank, trace)
    assert (fit["source"], fit["age"], fit["gain"]) == pytest.approx((2, 8, -1.e4))
    cropped = np.zeros_like(trace)
    cropped[4:] = -1.e4*bank[:28, 2]
    assert bearings.listen(bank, cropped)["opening"] == 5
    assert list(bearings.windows(bank, cropped, 32, allow_early=True)) == [(-4, 2, -1, True)]
    assert bearings.late(bank, trace[::-1])["decision"] == "unresolved"

    # A distinct address with the opposite kernel is indistinguishable at unknown gain.
    bank[:, 3] = -bank[:, 2]
    assert bearings.listen(bank, cropped)["decision"] == "unresolved"
    assert bearings.late(bank, trace)["decision"] == "unresolved"
    assert list(bearings.windows(bank, cropped, 32, allow_early=True)) == [None]


def test_extract_cannot_be_substituted(tmp_path):
    path = bearings.HERE
    shutil.copyfile(path/"beacons.json", tmp_path/"beacons.json")
    with np.load(path/"beacons.npz", allow_pickle=False) as data:
        rows = dict(data)
    rows["62032"][0, 0, 1] += .01
    np.savez(tmp_path/"beacons.npz", **rows)
    with pytest.raises(ValueError, match="local rates"):
        list(bearings.histories(tmp_path))
    (tmp_path/"beacons.json").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match="receipts"):
        list(bearings.histories(tmp_path))


def test_replay_without_a_chart_or_a_matched_run(monkeypatch):
    monkeypatch.setattr(geometry, "chart", lambda _: pytest.fail("read supplied chart"))
    monkeypatch.setattr(impulse, "paired", lambda *_: pytest.fail("paired calibration"))
    observed = bearings.measure()
    saved = json.loads((bearings.HERE/"bearings.json").read_bytes())
    original = json.loads((bearings.HERE/"single.json").read_bytes())["results"][0]["calibration"]
    assert observed["calibration"]["first"]["active_sha256"] == original["active"]
    assert observed["root_error"] < 1.e-10
    assert observed["midpoints"][2] < 1.e-10
    assert np.min(observed["inferred"]) > 1.
    assert observed["angles"] == pytest.approx(saved["angles"])
    assert len(observed["trials"]) == 8
    for new, old in zip(observed["trials"], saved["trials"], strict=True):
        assert new["seed"] == old["seed"]
        assert new["windows"] == old["windows"]
        pulse = beacon_replay.PLAN[new["seed"]]
        for output in (new["reports"], new["undated"]):
            assert all(x["correct"] for x in output)
        if pulse:
            assert new["one"]["decision"] == "unresolved"
            assert min(x["margin"] for x in new["reports"]) > 7600
            assert max(x["relative"] for x in new["reports"]) < .0043
            assert max(max(x["errors"]) for x in new["undated"]) < .0077
        else:
            assert new["one"]["decision"] == "quiet"
            assert all(x["retry"]["accepted"] == 0 for x in new["windows"])


def test_first_mistake_against_a_direct_fit():
    # The extended search makes a false choice on 62033 at home 0, write 7.
    log, tape, _ = receive.both(1804)
    response, _ = single.fit(log["faces"], tape["rate"])
    bank = bearings.banks(log["faces"], response)[0]
    third, record = list(bearings.histories(bearings.HERE))[2]
    assert record["drive"][0][:2] == [3, 308]
    picks = []
    for length in (32, 40):
        trace = third[0, 6:6+length].ravel()
        scores = []
        # Unknown signed gain. Fit both physical hypotheses directly.
        for start, site in ((12, 463), (3, 308)):
            shape = np.zeros((length, 3))
            begin = max(start-7, 0)
            age = max(7-start, 0)
            shape[begin:] = bank[age:age+length-begin, site]
            vector = shape.reshape(-1, 1)
            gain = np.linalg.lstsq(vector, trace, rcond=None)[0]
            scores.append(np.linalg.norm(trace-vector @ gain))
        picks.append(scores)
    assert picks[0] == pytest.approx([70.4904, 70.6497], abs=1e-3)
    assert picks[1][0] > 3*picks[1][1]
