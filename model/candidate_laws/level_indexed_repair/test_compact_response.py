"""Regressions for the shared-source measurements and their finite controls."""

from pathlib import Path
from runpy import run_path

LAW = Path(__file__).parent
SHAPE = LAW / "experiments/tidal_shape"


def test_covered_flip_cost():
    m = run_path(str(LAW / "openRSI/phase_marks/coverage.py"))
    m["matrices"]()
    m["bound"]()


def test_displaced_entrance_information():
    run_path(str(SHAPE / "entrance.py"))["check"]()


def test_compact_moments():
    run_path(str(SHAPE / "moments.py"))["check"]()


def test_oblique_sweep_resolution():
    run_path(str(SHAPE / "one_ray.py"), run_name="__main__")


def test_exterior_conditional_information():
    run_path(str(SHAPE / "overlaps.py"))["check"]()


def test_joint_grants(monkeypatch):
    reader = str(LAW / "openRSI/thermal/grants.py")
    monkeypatch.setattr("sys.argv", [reader])
    run_path(reader, run_name="__main__")


def test_central_work():
    for f in ("imbalance.py", "central.py"):
        run_path(str(LAW / "openRSI/thermal" / f))["check"]()


def test_sender_hold():
    run_path(str(LAW / "openRSI/phase_marks/reset_clock.py"))["check"]()


def test_oblique_echoes():
    run_path(str(SHAPE / "radar.py"))["check"]()


def test_steered_blocks():
    run_path(str(LAW / "openRSI/thermal/stream.py"))["check"]()


def test_hidden_work():
    folder = LAW / "openRSI/thermal"
    menu = run_path(str(folder / "acquire_profile.py"))["DOSES"]
    run_path(str(folder / "work_profile.py"))["check"](menu)
    run_path(str(folder / "passive_work.py"))["check"]()


def test_held_return_and_clock_bounds():
    for f in ("receipt_return.py", "period_clock.py"):
        run_path(str(LAW / "openRSI/thermal" / f))["check"]()


def test_repeated_source_dates():
    run_path(str(LAW / "openRSI/thermal/rate_transfer.py"))["check"]()


def test_delivery_window():
    run_path(str(LAW / "openRSI/thermal/delivery_window.py"))["check"]()


def test_delayed_payer_choice():
    run_path(str(LAW / "openRSI/thermal/payer_choice.py"))["check"]()


def test_transfer_clocks_and_directions():
    for name in (
        "pulses/headline.py",
        "pulses/meter.py",
        "two_signals/headline.py",
        "whole_pair.py",
    ):
        run_path(str(LAW / "openRSI/thermal" / name))["check"]()


def test_relative_source_clocks():
    for name in (
        "real_cost.py",
        "pulses/covariance.py",
        "pulses/reversal.py",
        "shells/headline.py",
    ):
        run_path(str(LAW / "openRSI/thermal" / name))["check"]()


def test_two_station_gravity():
    for name in ("fronts.py", "grant.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_overlapping_gravity_clocks():
    for name in ("windows.py", "latency.py", "boundary.py", "pilot.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_two_bit_gravity_clocks():
    for name in ("both.py", "cost.py", "route.py", "overlap.py", "price.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_transfer_gravity_clocks():
    for name in (
        "drift.py",
        "pulses.py",
        "prefixes.py",
        "three.py",
        "forty.py",
        "startup.py",
        "bypass.py",
        "one_station.py",
        "sweep.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_stored_work_and_stationary_comparison():
    for name in ("load.py", "one_payment.py", "intervening.py", "reversal.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_hidden_source_and_timed_probe():
    for name in (
        "profiles.py",
        "moments.py",
        "prediction.py",
        "shield.py",
        "receiver_843.py",
        "brackets.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_radial_response_and_offset_controls():
    for name in (
        "radial.py",
        "harmonic.py",
        "prefix_offsets.py",
        "relay_fraction.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_local_work_and_pulse_transfer():
    for name in (
        "local_bill.py",
        "grant_pair.py",
        "cross_dates.py",
        "bill_pulses.py",
        "ten_turns.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_crossed_clocks_and_source():
    for name in ("crossed.py", "positive_source.py", "seventh_date.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_clock_memory():
    run_path(str(LAW / "openRSI/thermal/shells/six_bits.py"))["check"]()


def test_relay_dates_and_release():
    for name in ("relay_dates.py", "two_sights.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_clock_rate_and_hold():
    for name in ("rate_limits.py", "whole_hold.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_ray_and_return_comparisons():
    for name in ("two_returns.py", "ray_choice.py"):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_local_prefix_clock():
    run_path(str(LAW / "openRSI/thermal/shells/next_gap.py"))["check"]()


def test_local_gravity_comparisons():
    for name in (
        "reserve.py",
        "phase.py",
        "reduction.py",
        "appointment.py",
        "first_tide.py",
        "dual_volume.py",
        "amplitude.py",
        "cycles.py",
        "two_cuts.py",
        "modular_source.py",
        "three_replies.py",
        "marked_time.py",
        "tick_spread.py",
        "work_transfer.py",
        "twin_rates.py",
        "door_entropy.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_outside_work_and_mean_gravity():
    for name in (
        "trace_moment.py",
        "held_recoil.py",
        "direct_gaps.py",
        "aperture.py",
        "third_grant.py",
        "mean_field.py",
        "light_bands.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_first_signs_transfer_and_release():
    for name in (
        "paired_release.py",
        "four_brackets.py",
        "first_signs.py",
        "neighbour_clocks.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_work_areas_and_pulse_returns():
    for name in (
        "work_faces.py",
        "job_count.py",
        "pulse_return.py",
        "echo_sweep.py",
        "pilot_bearings.py",
        "mixed_phase.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_price_exits_and_route_support():
    for name in (
        "fourth_price.py",
        "joint_disks.py",
        "exit_work.py",
        "exit_pairs.py",
        "six_exits.py",
        "carried_exits.py",
        "incidence.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_held_jobs_and_returns():
    for name in (
        "load_echo.py",
        "crossing_return.py",
        "return_split.py",
        "original.py",
        "price_bounds.py",
        "rim_jobs.py",
        "exposure_pair.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_local_return_comparisons():
    for name in (
        "loop_work.py",
        "donor_price.py",
        "loop_waits.py",
        "second_payment.py",
        "pair_mark.py",
        "return_difference.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_pilot_and_job_readings():
    for name in (
        "ballast.py",
        "front_axis.py",
        "pilot_report.py",
        "axis_report.py",
        "stored_order.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_passive_returns_and_coast_calibration():
    for name in (
        "passive_origin.py",
        "coast_ratio.py",
        "twin_return.py",
        "two_books.py",
        "coast_bound.py",
    ):
        run_path(str(LAW / "openRSI/thermal/shells" / name))["check"]()


def test_three_stamps():
    run_path(str(LAW / "openRSI/thermal/shells/three_stamps.py"))["check"]()


def test_shared_dispatch_clock():
    run_path(str(LAW / "openRSI/thermal/shells/dispatch_clock.py"))["check"]()
