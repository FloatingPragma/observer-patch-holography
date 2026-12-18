"""The paired chart uses a synchronous cut. Alternative splits test the clock."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import paired, paired_acquire, pulse, survey, transport_clock

HERE = Path(__file__).parent


def test_legal_pairs_and_shifted_representatives(monkeypatch):
    longitudinal = np.array([i + j / 2 for i, j in paired_acquire.SITES])
    np.testing.assert_array_equal(longitudinal, [0, 2, 0, 0, -2, 2, -2])
    groups = ((0, 2, 3), (1, 5), (4, 6))
    legal = {(a, b) for group in groups for a in group for b in group}
    original = paired.PAIRS.copy()
    assert len(original) == 17 and set(map(tuple, original)) == legal
    assert paired.verify_pairs()
    for simultaneous, shifted, direction in transport_clock.LABELS:
        assert simultaneous in legal and shifted not in legal
        a, b = shifted
        # At equal increments of s, the longitudinal shift and time shift cancel.
        np.testing.assert_allclose(
            np.sqrt(6) * longitudinal[[a, b]]
            + transport_clock.SHIFT * np.array([-direction, direction]),
            np.sqrt(6) * longitudinal[list(simultaneous)],
        )
    # A partial list or a full-size list containing shifted-only pairs is invalid.
    for invalid in (original[:15], np.vstack([original[:15], [5, 6], [6, 5]])):
        monkeypatch.setattr(paired, "PAIRS", invalid)
        with pytest.raises(ValueError, match="mismatched joint receipt"):
            paired.verify_pairs()


def test_real_panel_and_corruptions():
    log = json.loads((pulse.ROOT / "home.json").read_text())
    first, second, separation = paired_acquire.opposite(log)
    assert separation == 42
    with np.load(paired.ROOT / "primary.npz") as data:
        raw = dict(data)
    expected = [[arm[p] for p in paired_acquire.SITES] for arm in (first, second)]
    np.testing.assert_array_equal(raw["sites"], expected)
    assert raw["position"].shape == (41, 16, 2562)
    assert raw["preparation_checks"].shape == (6144, 3, 16)
    g, cross, w = paired.response(log, raw)
    assert np.max(abs(cross)) < 2e-5
    assert not np.any(np.any(w[:, :7] != 0, axis=1) & np.any(w[:, 7:] != 0, axis=1))
    # Direct sign demodulation at one sender and a different receiving site.
    shift = (raw["position"][20].astype(float) - raw["position"][0]) @ w[:, 3]
    measured = np.dot(raw["signs"][:, 2], shift) / (16 * float(raw["amplitude"]))
    assert g[20, 0, 2, 3] == pytest.approx(measured)
    bad = raw["signs"].copy()
    bad[:, 2] = bad[:, 1]
    with pytest.raises(ValueError, match="uncalibrated launch"):
        paired.response(log, dict(raw, signs=bad))
    with pytest.raises(ValueError, match="wrong opening"):
        paired.response(log, dict(raw, home_sha="unmatched"))
    stop = raw["late"].copy()
    stop[0] -= 1
    with pytest.raises(ValueError, match="count"):
        paired.response(log, dict(raw, late=stop))


def test_chart_repeat_and_timing():
    saved = json.loads((HERE / "survey.json").read_text())
    out = survey.report()
    assert len(saved["files"]) == 5 and out["files"] == saved["files"]
    assert out["primary_digest"] != out["repeat_digest"]
    d = np.asarray(out["geometry"]["squared_ranges"])
    assert d.shape == (17, 17)
    np.testing.assert_allclose(d, saved["geometry"]["squared_ranges"], atol=1e-9)
    np.testing.assert_allclose(d, d.T, atol=1e-12)
    np.testing.assert_allclose(np.diag(d), 0, atol=1e-12)
    gram = paired.gram(d)[1:4, 1:4]
    assert np.linalg.eigvalsh(gram).min() > 17
    # Other ranges have no exact Euclidean embedding.
    assert paired.embed(d)[0][-1] < -19
    fits = out["least_squares"]
    for dim in ["1", "2", "3", "4"]:
        assert fits[dim]["repeat"] == pytest.approx(
            saved["least_squares"][dim]["repeat"], abs=2e-5
        )
    assert fits["3"]["repeat"] < 0.04 < 0.13 < fits["2"]["repeat"]
    assert abs(fits["3"]["repeat"] - fits["4"]["repeat"]) < 0.0001
    assert out["collapsed"]["2"]["error"] < out["collapsed"]["3"]["error"]
    assert out["sensitivity"]["0.0"]["error"] > 0.09
    for key in ("clock", "clock_repeat"):
        assert 0.92 < out[key]["power"] < 0.93
        assert out[key]["errors"]["inverse"] < out[key]["errors"]["constant"]
    assert out["first_trigger_rmse"] == pytest.approx(0.59181, abs=2e-4)
    assert [x["launch"] for x in out["terminal"]] == [10, 16, 22]
    assert 1.58 < out["end_scale_ratio"] < 1.60
    assert len(out["trains"]) == 8
    for ray in out["trains"]:
        assert ray["travel_counts"] in [[5] * 3, [7] * 3]
        for gap in ray["intervals"]:
            assert gap["release_clock"] < gap["counts"] == 1 < gap["growth"]
            assert abs(gap["growth"] / gap["end_clock_prediction"] - 1) < 0.02


def test_transport_is_not_split_invariant():
    saved = json.loads((HERE / "clock_data" / "transport.json").read_text())
    result = transport_clock.audit()
    for key in ("primary", "repeat"):
        data = result[key]
        assert data["payload_sha256"] == saved[key]["payload_sha256"]
        assert data["common_calibration"]["max_abs"] < 0.0027
        assert 0.07 < data["spread"]["rms"] < 0.072
        assert data["spread"]["max_abs"] > 0.16
        assert data["spread"]["rms"] < data["wrong_split"]["rms"]
    cal = result["calibration"]
    assert cal["time_translation_rms"] < 0.001
    assert (
        abs(cal["equal_lags"]["relative_rms"] - cal["terminal_clock"]["relative_rms"])
        < 0.001
    )
