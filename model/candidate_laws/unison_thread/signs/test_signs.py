"""Regressions for the support proof, the protected replay and the loop holdout."""

import json
import numpy as np
import pytest

from . import follow, one, priority, read, select, wave_predict, wave_score
from ..compass import archive

HERE = select.HERE


def load(name):
    return json.loads((HERE / name).read_bytes())


def test_safe_signs_without_field_values():
    report = select.report()
    assert report == load("selection.json")
    np.testing.assert_array_equal(
        np.sum(list(report["counts"].values()), axis=0)[:5], [6198, 962, 22, 1, 0]
    )
    info, tape = archive.inputs("L3-1573001")
    mask, _ = select.compare(info, tape["lab"])
    assert mask[2, 738] and not mask[3, 738] and not mask[0, 2]
    assert np.all(mask[1:] <= mask[:-1])


def test_forecasts_use_original_contacts_only():
    report = priority.report()
    assert report["choice"] == follow.choice()
    assert report["close"] == load("priority.json")["close"]
    for key, panel in report["forecasts"].items():
        for e, obs in panel.items():
            want = load("priority.json")["forecasts"][key][e]
            assert obs["through"] == want["through"]
            assert obs["first_homes"] == want["first_homes"]
            assert obs["error"] < 1e-9 and obs["gap"] > 1e-7


def test_complete_matching_receipts():
    for path, choice, file in [
        ("view", None, "results.json"),
        ("long", follow.choice(), "long.json"),
    ]:
        out = read.report(HERE / path, choice)
        assert out["receipt"] == load(file)["receipt"]
        assert out["error"] < 1e-7
        np.testing.assert_allclose(
            out["response_norm"], load(file)["response_norm"], atol=1e-8
        )
    assert load("view/receipts.json")["odd"]["first_word"] == 1
    assert load("view/receipts.json")["even"]["first_appointment"] == 39
    assert load("long/receipts.json")["even"]["first_appointment"] == 16
    assert one.report()["tail"] == pytest.approx(load("one.json")["tail"], abs=1e-9)


def test_frozen_wave_design():
    expected = load("wave/forecast.json")
    panel = wave_predict.report()
    assert panel["inputs"] == expected["inputs"]
    assert panel["edges"] == expected["edges"] == []
    assert panel["common"] == expected["common"]
    assert len(panel["common"]) == 100 and max(panel["common"]) < 11
    np.testing.assert_allclose(panel["singular"], expected["singular"], atol=1e-8)


def test_measured_wave_and_competing_controls():
    out = wave_score.report()
    expected = load("wave/results.json")
    assert (out["forecast"], out["answers"]) == (
        expected["forecast"],
        expected["answers"],
    )
    np.testing.assert_allclose(out["singular"], expected["singular"], atol=1e-8)
    assert out["surface_error"] == pytest.approx(expected["surface_error"], abs=1e-7)
    assert out["surface_upper"] > 0.01 and out["single_upper_bound"] < 0.01
    # An arbitrary single waveform has rank at most one under the same projection.
    direct, fixed, _, _, u, v, s = wave_predict.model(*wave_predict.data(), [])
    signal = np.outer(np.arange(648), np.sin(np.arange(11))) + np.arange(648)[:, None]
    y = signal.T.reshape(direct.shape) + fixed
    test = wave_score.scores(u.T @ wave_predict.centered(y - fixed) @ v, np.diag(s[:4]))
    assert test["best_single"] < 1e-15 and test["surface_upper"] < 0.01


def test_independent_score_and_complex_rotation():
    from . import phase_wave, wave_audit

    second = wave_audit.report()
    first = load("wave/results.json")
    assert abs(second["surface_error"] - first["surface_error"]) < 1e-8
    assert abs(second["rank_one_residual"] - first["best_single"]) < 1e-8
    turned = phase_wave.report()
    assert (
        abs(
            turned["rank_two_residual"]
            - load("wave/derotated.json")["rank_two_residual"]
        )
        < 1e-8
    )
    assert turned["upper_bound"] < 0.01 and turned["surface_tail"] > 0.01
    info, tape = wave_predict.data()
    rot = phase_wave.phases(info, tape["lab"])
    y = np.load(HERE / "wave/answers.npy", allow_pickle=False)
    np.testing.assert_allclose(
        phase_wave.undo(phase_wave.undo(y, rot), rot.conj()), y, atol=1e-10
    )
