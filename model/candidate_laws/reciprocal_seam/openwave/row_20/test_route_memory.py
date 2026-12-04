from fractions import Fraction

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_20 import route_memory as study


def test_closed_current_with_zero_charge_has_a_stationary_nonzero_period():
    chart = study.aperture()
    rim, _ = study.bare_rim(chart)
    circuit = study.around(rim)
    field = ElectricField(chart.edges, dict.fromkeys(circuit, 3), faces=chart.faces)
    assert set(field.divergence().values()) == {0}
    assert all(sum(field.read(a, b) for a, b in study.around(face)) == 0 for face in chart.faces)
    field.step()
    assert set(field._magnetic.values()) == {0}
    assert [field.read(a, b) for a, b in circuit] == [3] * 10
    assert [field.read(b, a) for a, b in circuit] == [-3] * 10
    assert sum(field.read(a, b) for a, b in circuit) == 30


def test_filling_the_detector_changes_the_free_read_at_the_next_tick():
    chart = study.aperture()
    rim, _ = study.bare_rim(chart)
    terminal = {"routed": ["3"] * len(rim), "parked": ["0"] * len(rim)}
    response = study.opened_rim_control(chart, rim, terminal)
    # B' = -h * 30 and each of the ten E readings then receives h * B'.
    assert Fraction(response["magnetic_on_added_face"]) == -10
    assert Fraction(response["period_after_one_tick_thirds"]) == -Fraction(10, 3)


def test_same_charge_and_clock_give_the_opposite_period_on_the_reversed_booking():
    chart = study.aperture()
    rim, _ = study.bare_rim(chart)
    negative = study.compare(chart, rim, study.STEM, rim, -1, background=1)
    assert negative["booked_clock_ticks"] == 22
    assert negative["terminal_detector_thirds"] == {"routed": ["-2"] * 10, "parked": ["1"] * 10}
    for read in negative["readings"]:
        assert read["different_electric"] == 10 and read["different_magnetic"] == 0
        assert Fraction(read["routed_period_thirds"]) - Fraction(read["parked_period_thirds"]) == -30
        assert Fraction(read["rim_quadratic_excess_thirds_squared"]) == 15


def test_voltage_separates_closed_circulation_from_an_open_charge_transfer():
    chart = study.aperture()
    rim, _ = study.bare_rim(chart)
    arms = [{"terminal_detector_thirds": {"routed": [str(sign * 3)] * len(rim), "parked": ["0"] * len(rim)}}
            for sign in (1, -1)]
    record = study.voltage_control(chart, rim, *arms)
    assert record["component_owners"] == 894
    assert record["closed_forward_and_reverse_thirds"] == ["0", "0"]
    outward, matched, inward = map(Fraction, record["open_forward_matched_open_reverse_thirds"])
    assert outward == -inward and matched == 0
    # Keeping just the ten-edge ring gives a 1-edge and a 9-edge path in
    # parallel. Adding the other enrolled routes lowers the unit resistance.
    assert 0 < outward / 3 < Fraction(9, 10)
