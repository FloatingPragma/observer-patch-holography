"""Observer reports on the cleared 1486 opening."""

from pathlib import Path
from runpy import run_path

THERMAL = Path(__file__).parent / "openRSI/thermal"


def test_admission_totals():
    for reader in ("admissions", "single", "pair"):
        run_path(str(THERMAL / "pulses" / (reader + ".py")))["check"]()


def test_two_receivers():
    for reader in ("probes", "facts"):
        run_path(str(THERMAL / "pulses" / (reader + ".py")))["check"]()


def test_two_releases():
    for reader in ("headline", "double", "optics"):
        run_path(str(THERMAL / "shells" / (reader + ".py")), run_name="__main__")


def test_unmarked_exposures():
    run_path(str(THERMAL / "shells/cuts.py"))["check"]()


def test_direct_pulses_and_acknowledgements():
    run_path(str(THERMAL / "shells/pilots.py"))["check"]()


def test_flight_time_at_extreme_purchases():
    run_path(str(THERMAL / "shells/roles.py"))["check"]()


def test_one_clock_rate_interval():
    run_path(str(THERMAL / "shells/envelope.py"))["check"]()


def test_half_turns_at_40():
    run_path(str(THERMAL / "shells/halfturns.py"))["check"]()


def test_probe_transit_times():
    run_path(str(THERMAL / "shells/transit.py"))["check"]()


def test_minimum_probe_speed():
    run_path(str(THERMAL / "shells/coast.py"), run_name="__main__")


def test_same_launches_across_purchases():
    run_path(str(THERMAL / "shells/scan.py"))["check"]()


def test_exchange_spread_on_two_direct_books():
    run_path(str(THERMAL / "shells/exchanges.py"))["check"]()


def test_bearings_across_eight_clocks():
    run_path(str(THERMAL / "shells/bearings.py"))["main"]()


def test_early_mark_thresholds():
    run_path(str(THERMAL / "shells/early.py"))["check"]()


def test_partial_turn_cancellation():
    run_path(str(THERMAL / "shells/cancel.py"))["check"]()


def test_one_unit_source_reading():
    run_path(str(THERMAL / "shells/hidden.py"))["check"]()


def test_one_bit_with_simultaneous_starts():
    run_path(str(THERMAL / "shells/boundaries.py"))["check"]()


def test_clock_marks_on_eighteen_purchases():
    run_path(str(THERMAL / "shells/small.py"))["check"]()


def test_two_local_tidal_ratios():
    run_path(str(THERMAL / "shells/two_readings.py"))["main"]()


def test_tangent_launch_on_complete_blocks():
    run_path(str(THERMAL / "shells/tangent.py"))["check"]()


def test_intervals_across_repeated_clearances():
    run_path(str(THERMAL / "shells/renew.py"))["check"]()


def test_two_funding_lines_and_four_releases():
    run_path(str(THERMAL / "shells/wide.py"))["check"]()


def test_three_reports_on_seven_grants():
    run_path(str(THERMAL / "shells/seven.py"))["check"]()


def test_delivered_counts_and_held_out_fringe():
    run_path(str(THERMAL / "shells/news.py"))["check"]()
    run_path(str(THERMAL / "shells/fringe.py"))["check"]()


def test_detuning_and_pulse_dates():
    run_path(str(THERMAL / "shells/pulse_dates.py"))["check"]()
    run_path(str(THERMAL / "shells/detuning.py"))["check"]()


def test_price_and_contrast_predictions():
    run_path(str(THERMAL / "shells/mark_prices.py"))["check"]()
    run_path(str(THERMAL / "shells/joint_prices.py"))["check"]()
    run_path(str(THERMAL / "shells/one_boundary.py"))["check"]()
    run_path(str(THERMAL / "shells/pooled.py"))["check"]()
    run_path(str(THERMAL / "shells/six_scans.py"))["check"]()
    run_path(str(THERMAL / "shells/contrast_only.py"))["main"]()


def test_three_reply_budget():
    run_path(str(THERMAL / "shells/minimal.py"), run_name="__main__")
