"""Check the two 1486 preparations and the independent flight controls."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent / "openRSI" / "phase_marks"


def test_message_levels():
    run_path(str(HERE / "levels.py"))["check"]()


def test_six_marks():
    run_path(str(HERE / "five.py"))["check"]()


def test_flight_controls():
    run_path(str(HERE / "flights.py"))["check"]()


def test_order_on_ring_and_free_paths():
    functions = run_path(str(HERE / "order.py"))
    functions["probes"]()
    functions["ring"]()


def test_spending_at_23():
    run_path(str(HERE / "beam.py"), run_name="__main__")


def test_contacts_and_three_tidal_traces():
    run_path(str(HERE / "kicks.py"))["check"]()


def test_longitudinal_triangle():
    triangle = run_path(str(HERE / "tri.py"))
    for positive in (True, False):
        triangle["check"](positive)


def test_one_update_across_the_704_settings():
    run_path(str(HERE.parent / "first_tick" / "device.py"))["check"]()


def test_clock_messages_and_grants():
    run_path(str(HERE.parent / "first_tick/arrival.py"))["check"]()
    run_path(str(HERE.parent / "first_tick/driven.py"))["check"]()


def test_sponsor_prediction_and_late_grant():
    for script in ("sponsors.py", "delayed.py"):
        run_path(str(HERE / script), run_name="__main__")


def test_two_way_registration():
    for script in ("collapse.py", "tail_meter.py"):
        run_path(str(HERE.parent / "clock/returns" / script), run_name="__main__")


def test_coherent_arrivals_at_10():
    run_path(str(HERE / "coherent.py"))["check"]()


def test_two_free_echoes_after_the_pulse():
    run_path(str(HERE.parent / "clock/returns/radar.py"))["check"]()


def test_oblique_clocks_and_packet_readings():
    for script in ("oblique.py", "match5.py", "other5.py", "packets.py"):
        run_path(str(HERE.parent / "clock/returns" / script), run_name="__main__")


def test_three_paths_and_range():
    run_path(str(HERE.parent / "clock/returns/corridor.py"))["check"]()


def test_priority_flat_range_and_source():
    run_path(str(HERE.parent / "clock/returns/priority.py"))["check"]()


def test_three_receipt_calendars():
    run_path(str(HERE.parent / "clock/returns/three_rates.py"))["check"]()


def test_two_inputs_and_registration_waits():
    run_path(str(HERE.parent / "clock/returns/receiver.py"))["check"]()


def test_frequency_samples_and_direct_range():
    run_path(str(HERE.parent / "clock/returns/sweep.py"))["check"]()


def test_one_grant_energy():
    run_path(str(HERE / "energy.py"))["check"]()


def test_normal_source_return_and_angles():
    run_path(str(HERE.parent / "clock/returns/apex.py"))["check"]()


def test_long_passive_period():
    run_path(str(HERE / "period.py"))["check"]()


def test_five_counts_time_the_four_gaps():
    run_path(str(HERE / "quarters.py"))["check"]()


def test_decode_the_cleared_reports_at_ten():
    run_path(str(HERE / "doors.py"))["check"]()


def test_predict_the_return_at_p():
    run_path(str(HERE / "echo.py"))["check"]()


def test_history_retained_by_the_clock():
    run_path(str(HERE / "history.py"))["check"]()


def test_price_the_echo_on_two_books():
    run_path(str(HERE / "payday.py"))["check"]()
