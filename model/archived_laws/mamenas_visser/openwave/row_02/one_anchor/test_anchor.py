from .__main__ import forward, scoped_inputs


def test_no_physical_mass_enters_the_dimensionless_forward_test():
    inputs = scoped_inputs()
    assert all(set(r) == {"rest_gap", "gap_interval"} for lab in inputs[-1].values() for r in lab.values())
    one = forward(1.0, *inputs)
    two = forward(2.0, *inputs)
    for a, b in zip(one, two, strict=True):
        assert a["middle_to_terminal"] == b["middle_to_terminal"]
        assert b["predicted_MeV"] == 2 * a["predicted_MeV"]
        for observer in ("A", "B"):
            assert a["held_travel"][observer]["covers_fixed_booking_forecast"]
            assert b["held_travel"][observer]["interval"] == [2*x for x in a["held_travel"][observer]["interval"]]
