import json
import math

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.quantum_transfer import spectroscopy as spec


def independent_trace(frequencies):
    # Direct harmonics, independent of the Collider chart and its normal modes.
    times = np.arange(spec.WAITS)
    phases = np.sin(np.outer(times, frequencies) + np.arange(len(frequencies))) @ (
        0.1 + 0.02 * np.arange(len(frequencies)))
    return {
        "parked_X_yes": round(0.9 * spec.SHOTS),
        "parked_Y_yes": spec.SHOTS // 2,
        "phase_absolute_ceiling_nanorad": spec.SCALE,
        "marked_Y_yes": [round((1 + 0.8 * math.sin(phi)) * spec.SHOTS / 2) for phi in phases],
    }


def test_counts_recover_three_independently_chosen_lines():
    frequencies = [0.516, 0.763, 0.961]
    bands = spec.fit(independent_trace(frequencies))
    for (low, high), frequency in zip(bands, frequencies, strict=True):
        assert low <= frequency <= high
        assert high - low < 0.001


def test_fourth_resolved_line_falsifies_the_stationary_three_line_description():
    with pytest.raises(ValueError, match="contradicted"):
        spec.fit(independent_trace([0.516, 0.763, 0.961, 1.323]))


def test_a_phase_needs_visibility_and_a_calibrated_branch():
    record = independent_trace([0.516, 0.763, 0.961])
    with pytest.raises(ValueError, match="gain calibration"):
        spec.phase_intervals({**record, "phase_absolute_ceiling_nanorad": 2 * spec.SCALE})
    with pytest.raises(ValueError, match="reference visibility"):
        spec.phase_intervals({**record, "parked_X_yes": spec.SHOTS // 2})


@pytest.mark.parametrize("bank", ["marked_Y_yes", "held_Y_yes"])
def test_gain_ceiling_must_admit_the_recorded_phases(bank):
    data = json.loads((spec.HERE / "spectroscopy.json").read_bytes())
    receiver = data["panels"]["native/receiver"]
    with pytest.raises(ValueError, match="exceeds the calibrated gain ceiling"):
        spec.phase_intervals({**receiver, "phase_absolute_ceiling_nanorad": 0}, bank)


def test_boolean_is_not_a_detector_count():
    record = independent_trace([0.516, 0.763, 0.961])
    with pytest.raises(ValueError, match="binary count"):
        spec.phase_intervals({**record, "parked_Y_yes": False})


def test_clock_replacement_and_field_intervention_have_different_signatures():
    result = json.loads((spec.HERE / "spectroscopy.json").read_bytes())
    slow = result["common_scale_from_slow_receiver_hand_billionths"]
    assert slow[0] < 4 / 3 * spec.SCALE < slow[1]
    native = result["panels"]["native/receiver"]["per_material_action_billionths"]
    scaled = result["native_lines_per_slow_receiver_action_billionths"]
    for a, b in zip(scaled, native, strict=True):
        low, high = spec.divide(a, b)
        assert low < 4 / 3 < high
    dwell = sorted(result["changed_field_over_native_per_line_billionths"])
    assert all(a[1] < b[0] for a, b in zip(dwell, dwell[1:]))
    for a, b in result["receiver_over_sender_native_billionths"]:
        assert 0.99972 * spec.SCALE < a <= spec.SCALE <= b < 1.00028 * spec.SCALE
    for held in result["held_receiver_from_sender_lines"].values():
        for (lo, hi), (a, b) in zip(held["forecast_nanorad"], held["held_nanorad"], strict=True):
            assert lo <= a <= b <= hi
