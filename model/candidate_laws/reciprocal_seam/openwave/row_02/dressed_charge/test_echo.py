"""Checks of the finite count decoder and the discrete c4 transfer."""

import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import echo
from model.candidate_laws.reciprocal_seam.openwave.row_31.loop_phase import loop_phase


def training_only():
    raw = json.loads(echo.READINGS.read_bytes())
    bank = raw["training"]["field_calorimeter"]
    cal = raw["mode_calibration"]
    return {
        "shots_each_bank": raw["shots_each_bank"],
        "training_delay": raw["training_delay"],
        "training": {"field_calorimeter": {"quanta_per_mode": bank["quanta_per_mode"]}},
        "mode_calibration": {
            "shots_each": cal["shots_each"],
            "quadrature_counts": cal["quadrature_counts"],
        },
    }


def test_counts_need_no_law_or_held_arrays(monkeypatch):
    data = training_only()
    monkeypatch.setattr(echo, "source_law", None)
    angles, q = echo.invert(data)
    assert angles.shape == q.shape == (2, 26)
    assert np.all((0 < angles) & (angles <= np.pi / 3))
    np.testing.assert_allclose(q.sum(axis=1), [0.03513810649334, 0.04127810817016])
    np.testing.assert_allclose(
        echo.phase_difference(data, angles), [0.05504399089738, 0.06355324311100]
    )


def test_silent_channel_and_bad_clocks():
    data = training_only()
    data["training"]["field_calorimeter"]["quanta_per_mode"][0] = 0
    _, q = echo.invert(data)
    assert q[0, 0] == 0 < q[1, 0]
    cal = data["mode_calibration"]
    for bad in (cal["shots_each"] // 2, cal["shots_each"]):
        cal["quadrature_counts"][0] = bad
        with pytest.raises(ValueError, match="phase hand"):
            echo.invert(data)
    data["training_delay"] = 4
    with pytest.raises(ValueError, match="two-record"):
        echo.invert(data)


def test_interior_extrema():
    angles = np.array([[np.pi - 0.1, 2 * np.pi - 0.1],
                       [np.pi + 0.2, 2 * np.pi + 0.2]]) / 7
    low, high = echo.returns(7, angles, np.ones_like(angles))
    assert high[0] == 4 and low[1] == 0
    assert np.all(low < high)


def test_held_modes_and_clock_controls():
    result = echo.run()
    saved = json.loads(echo.RECEIPT.read_bytes())
    echo.verify(result, saved)
    four, seven = result["held"]["4"], result["held"]["7"]
    for panel in (four, seven):
        assert panel["c4"]["disjoint_modes"] == panel["c4"]["disjoint_bins"] == []
        assert panel["gap_as_turn_refitted"]["disjoint_bins"] == [0, 1, 2]
    assert len(four["gap_as_turn_refitted"]["disjoint_modes"]) == 9
    assert len(seven["gap_as_turn_refitted"]["disjoint_modes"]) == 18
    np.testing.assert_allclose(
        four["c4"]["predicted_number_bins"], four["reflected_turn"]["predicted_number_bins"]
    )
    assert seven["reflected_turn"]["disjoint_bins"] == [0, 1, 2]
    assert set(range(26)) - set(seven["reflected_turn"]["disjoint_modes"]) == {10, 22}
    saved["counts_only"]["vacuum_amplitude"][0] = 1
    with pytest.raises(AssertionError):
        echo.verify(result, saved)


def test_detect_incompatible_held_record():
    data = json.loads(echo.READINGS.read_bytes())
    bank = data["held"]["4"]["measurement"]["field_calorimeter"]
    bank["quanta_per_mode"][9] = 0
    with pytest.raises(ValueError, match="held mode"):
        echo.compare_bank(
            4, bank, data["shots_each_bank"], echo.invert(data),
            echo._infer(data, gap_as_turn=True),
        )


def test_covariance_and_raw_phase_agree_past_last_return():
    # Keep the same c2 chart. Evolve raw seams and faces in exact rationals,
    # then compare vacuum overlaps with the diagonal mode formula.
    chart = loop_phase.level1_chart()
    vacuum = loop_phase.Vacuum(chart)
    d = chart.kick(chart.seams.index((10, 13)), 10, 3)
    theta, q = echo.source_law()
    data = json.loads(echo.READINGS.read_bytes())
    np.testing.assert_allclose(theta, data["step_angles"], atol=1e-13, rtol=0)
    _, gradient, _ = chart.matrices()
    background = tuple(map(int, gradient[:, 10]))

    def phase(n):
        return loop_phase.phase_kappa(chart, background, [(d, n)], [(d, 0)]) / echo.KAPPA

    for n in (0, 1, 2, 4, 7, 23):
        v = vacuum.visibility(chart, [(d, n)], [(d, 0)], echo.KAPPA)
        expected = np.exp(q @ (np.cos(n * theta) - 1))
        np.testing.assert_allclose(v, expected, rtol=0, atol=1e-13)
        delta = float(phase(2 * n) - 2 * phase(n))
        expected = q @ (2 * np.sin(n * theta) - np.sin(2 * n * theta))
        np.testing.assert_allclose(delta, expected, rtol=0, atol=1e-13)
    assert phase(4) - 2 * phase(2) == echo._raw_phase_difference()
