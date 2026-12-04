from fractions import Fraction as Q

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.optics import (
    RECEIPT, contrasts, experiment, matches,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.source_response import pulse_reader


@pytest.fixture(scope="module")
def measured():
    return experiment()


def test_source_switched_alarm_and_stationary_tag(measured):
    observed = measured["source_and_launch"]
    expected = {"ordinary/left": 1, "right_plus/left": 2, "left_minus/left": 3}
    for arm, raw in expected.items():
        assert observed[arm]["first_positive_right_head_raw"] == raw
        assert observed[arm]["first_positive_right_head_even"] == 1
    assert measured["right_plus_left_launch_energies_at_1"] == {
        "sham": ["0", "2/9"], "plus": ["2/9", "1/18"], "minus": ["2/9", "1/2"]
    }
    assert measured["timing_controls_even_right_arrival"] == {
        "park_first_booking": 2, "seams_first_law": 2,
    }


def test_rank_direction_and_rejected_material_preparation(measured):
    assert measured["single_seam_transfer"]["hankel_determinant"] == "-68/94143178827"
    assert measured["middle_energy_template_determinant"] == "5/108"
    rejected = measured["source_and_launch"]["neutral_star/right"]
    assert all(len(changed) == 3 for changed in rejected["unrestored_owner_stock_before_after_by_sign"].values())
    assert matches(RECEIPT, measured)


def test_detector_rejects_nonreciprocal_tag_contrasts():
    with pytest.raises(ValueError, match="polarization"):
        contrasts([(Q(1),)], [(Q(3),)], [(Q(0),)])


def test_source_and_wait_from_local_clock_and_two_polarities():
    measured = pulse_reader.experiment()
    assert matches(pulse_reader.OUT, measured)
    bits = {(r["source"], r["withheld"]): tuple(r["bits_plus_minus"]) for r in measured["cases"]}
    assert bits[-1, 0] == bits[1, 1] == (True, False)
    assert bits[1, 0] == bits[-1, 1] == (False, True)
    assert bits[0, 0] == bits[0, 1] == (True, True)
    with pytest.raises(ValueError, match="Clock does not separate"):
        pulse_reader.decode((.31, .88), (True, False), [-1, 1])
