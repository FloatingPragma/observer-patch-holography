import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.charged_wave_ranging import (
    identifiability as magnetic,
)


def test_source_and_instrument_changes():
    data = json.loads(magnetic.RECEIPT.read_text())
    report = magnetic.analyze(data)
    assert data["inference"] == report
    for name, h, area, gain in (
        ("source_13", 1, 1, 1),
        ("source_13_rescaled_field", 2, 4, 1),
        ("source_13_changed_pickup", 1, 1, 1.25),
    ):
        readings = report[name]
        assert readings["faces_consistent_with_unit_area_ratio"] == (27 if area == 1 else 0)
        assert readings["faces_consistent_with_quadrupled_area"] == (27 if area == 4 else 0)
        for key, expected, tolerance in (
            ("field_step_ratio_to_source_10", h, 0.00002),
            ("envelope_of_all_27_area_ratios_to_source_10", area, 0.005),
            ("pickup_gain", gain, 0.000002),
        ):
            low, high = readings[key]
            assert expected - tolerance < low <= expected <= high < expected + tolerance


@pytest.mark.parametrize(
    ("arm", "channel"),
    [
        ("reverse", "electric_counter_at_33_toward_74"),
        ("loop", "face_pickup_after"),
        ("magnet", "face_pickup_before_divisions"),
    ],
)
def test_reversed_reference_and_pickup_check_each_other(arm, channel):
    data = json.loads(magnetic.RECEIPT.read_text())
    record = data["banks"]["source_13_changed_pickup"]["arms"][arm]
    record[channel] = round(0.8 * record[channel])
    with pytest.raises(AssertionError):
        magnetic.analyze(data)


def test_three_step_readers_must_admit_the_same_value():
    data = json.loads(magnetic.RECEIPT.read_text())
    arms = data["banks"]["source_10"]["arms"]
    # Each changed estimate overlaps the forward reader. The reverse reader
    # ends below 0.33333251 and the pickup starts above 0.33333310.
    arms["reverse"]["electric_counter_at_33_toward_74"] += 196_608
    arms["loop"]["face_pickup_after"] += 20_000_000
    with pytest.raises(AssertionError, match="no common value"):
        magnetic.analyze(data)


@pytest.mark.parametrize(("arm", "pickup"), [("reverse", 0), ("loop", 4_000_000), ("blank", 1)])
def test_pre_step_pickup_checks_every_magnetic_preparation(arm, pickup):
    data = json.loads(magnetic.RECEIPT.read_bytes())
    data["banks"]["source_13_changed_pickup"]["arms"][arm]["face_pickup_before_divisions"] = pickup
    with pytest.raises(AssertionError, match="pickup"):
        magnetic.analyze(data)
