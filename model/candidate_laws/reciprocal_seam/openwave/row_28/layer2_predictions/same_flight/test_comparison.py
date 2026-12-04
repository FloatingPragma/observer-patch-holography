import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.layer2_predictions.same_flight import comparison as study


def test_joint_calibration_and_held_pair():
    record = study.result()
    assert study.matches(study.OUT, record)
    assert len(record["material_calibrations"]) == 3
    assert record["quadrature_banks"] <= study.timing.BANK_LIMIT
    assert record["charged_herald_probability"] == "1/2"
    for arm, panel in record["comparisons"].items():
        q_expected = .75 if arm == "timing_change" else 1.
        ratio = 1. if arm == "same_rate" else 2.
        for observed in panel["lines_low_to_high"].values():
            assert len(observed) == 3
            for mode in observed:
                lo, hi = mode["one_plus_s"]
                assert lo <= ratio <= hi and hi-lo < .004
                lo, hi = mode["duration_over_spectrum"]
                assert lo <= q_expected <= hi and hi-lo < .004
                phase_lo, phase_hi = mode["phase_only_ratio"]
                assert lo <= phase_lo <= q_expected <= phase_hi <= hi
                assert mode["admits_unit_ratio"] == (arm != "timing_change")
                assert mode["admits_power_prediction"] == (arm == "same_rate")
    for panel in record["field_markers"].values():
        assert [key for key, trial in panel["trials"].items() if trial["complete_pair"]] == ["paired"]
    control = record["primitive_field_control"]
    assert control["clocks"] == record["comparisons"]["different_rates"]["clocks"]
    for modes in control["lines_low_to_high"].values():
        assert all(m["admits_unit_ratio"] and not m["admits_power_prediction"] for m in modes)


def test_causal_marker_reader_rejects_ambiguous_or_unidentified_writes():
    template = [0, 0, 100, -30, 8, 24]
    assert study.decode_counts([1, 0, 100, -31, -92, 54], template) == [(3, 1), (5, -1)]
    with pytest.raises(ValueError, match="unique pulse"):
        study.decode_counts([70, 0], template)
    with pytest.raises(ValueError, match="training pulse"):
        study.decode_counts([0], [1, -2, 0])
    with pytest.raises(ValueError, match="unique pulse"):
        study.decode_counts([2], [3])
