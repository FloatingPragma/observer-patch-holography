import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.charged_wave_ranging import bearing


def stored():
    return (
        json.loads(bearing.RECEIPT.read_bytes()), json.loads(bearing.wave.RECEIPT.read_bytes()),
        json.loads((bearing.HERE / "clocks.json").read_bytes()),
    )


def test_angle_requires_two_independent_counter_channels():
    with pytest.raises(ValueError):
        bearing.direction([[1, 2], [2, 4]], [50, 100])
    with pytest.raises(ValueError):
        bearing.direction([[10000, 0], [0, 10000]], [0, 1])


@pytest.mark.parametrize("scale", [1, -3, 5])
def test_gain_or_polarity_preserves_original_port_line(scale):
    first = [-33555, -13814]
    changed = [scale * v for v in first]
    # Opposite boundary errors from independent quantized differences.
    lower, upper = bearing.determinant_interval(
        [first[0] + 1, first[1] - 1], [changed[0] - 1, changed[1] + 1]
    )
    assert lower <= 0 <= upper


def test_second_port_is_a_held_forecast():
    data, wave, clocks = stored()
    trial = next(arm for arm in data["marked_trials"]
                 if wave["trials"][arm["wave_trial"]]["orientation"] == "reverse"
                 and arm["local_counter_pairs"] is not None)
    trial["local_counter_pairs"][1][1] += 13
    with pytest.raises(AssertionError):
        bearing.analyze(data, wave, clocks)


def test_all_marks_and_both_beacons_are_required():
    data, wave, clocks = stored()
    assert bearing.analyze(data, wave, clocks) == data["comparison"]
    data["marked_trials"].pop()
    with pytest.raises(ValueError):
        bearing.analyze(data, wave, clocks)


@pytest.mark.parametrize(("field", "other"), [
    ("receiver", 0), ("outward_peers", [3, 16]),
    ("receiver_0_closed_launch_rank", 2), ("beacon_comparison_age", 7),
])
def test_receiver_and_calibration_identity(field, other):
    data, wave, clocks = stored()
    data[field] = other
    with pytest.raises(ValueError, match="aperture or recognition age"):
        bearing.analyze(data, wave, clocks)


@pytest.mark.parametrize("relabel", [True, False])
def test_single_sample_cannot_identify_the_changed_law_return(relabel):
    data, wave, clocks = stored()
    control = data["recommissioned_unit_area_control"]
    arrival = control["events_on_recommissioned_receiver"][3]
    for t, pair in enumerate(control["primary_return_counter_pairs"]):
        if t != arrival:
            pair[1] = pair[0]
    if relabel:
        control["receiver_calibration"][:2] = [0, 0]
    with pytest.raises(ValueError, match="independent forward pilot"):
        bearing.analyze(data, wave, clocks)
