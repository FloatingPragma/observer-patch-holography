"""Verify the common source price independently of a fit to the later order."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent / "experiments"
READERS = (HERE / "source_cone_geometry/free_release/ow26_closure/enclosed_current"
           / "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep"
           / "higher_dose/signed_clock/source_transfer/source_reading/adjacent_response"
           / "same_flight_prices/work_chart/turnaround/interval_clocks/carried_source"
           / "exterior_balance/three_readers")


def test_shared_price_and_matched_issues():
    run_path(str(READERS/"transfer.py"))["check"]()


def test_radial_contrast_and_return():
    run_path(str(HERE/"cut_variance/nested_sources/annular_balance/motion_and_light/chords.py"))["check"]()


def test_spatial_turn_and_fixed_volume():
    run_path(str(HERE/"cut_variance/nested_sources/annular_balance/motion_and_light/rings.py"))["check"]()


def test_unchanged_path_and_held_ratio():
    reader = run_path(str(READERS/"loops.py"))
    reader["proof"](reader["paths"]())


def test_independent_speeds_and_clock_ratio():
    source = HERE/"cut_variance/nested_sources/annular_balance/motion_and_light/two_speeds.py"
    run_path(str(source))["check"]()


def test_first_report_geometry_and_delayed_replacement():
    run_path(str(READERS/"survey/ruler.py"))["check"]()
    run_path(str(READERS/"survey/volume.py"))["check"]()


def test_relay_history_and_next_contact():
    run_path(str(READERS/"survey/relay.py"))["check"]()


def test_local_work_sky_and_reference_transfer():
    sky = (READERS.parents[4]/"source_meter/source_profile/exterior_flights/bearings/two_stars/sky")
    for reader in ("read.py", "radial.py", "transfer.py", "local.py",
                   "joint/read.py", "joint/orders.py", "joint/later.py"):
        run_path(str(sky/reader))["check"]()


def test_reciprocal_launch_calibration():
    source = HERE/"cut_variance/nested_sources/annular_balance/motion_and_light/reciprocal.py"
    run_path(str(source))["check"]()


def test_tidal_shape_and_two_opposed_pilots():
    run_path(str(HERE/"tidal_shape/replay.py"))["check"]()
    run_path(str(HERE/"tidal_shape/oblique.py"))["check"]()


def test_five_free_probes_and_three_work_surveys():
    run_path(str(HERE/"tidal_shape/five.py"))["check"]()


def test_reversed_returns_and_fixed_source_collar():
    for file in ("read.py","source.py"):
        run_path(str(HERE/"tidal_shape/loops"/file))["check"]()


def test_relay_durations_and_changed_funding_at_12():
    for file in ("ring.py", "network.py", "reach.py"):
        run_path(str(HERE / "tidal_shape/loops" / file))["check"]()


def test_three_returns_and_an_independent_clock_comparison():
    for file in ("clock_three.py", "retarded.py", "motion_three.py", "three/payer.py",
                 "three/collision.py", "three/form.py", "three/scale.py"):
        run_path(str(HERE / "tidal_shape" / file))["check"]()


def test_fixed_link_through_settlement():
    import subprocess
    import sys

    import pytest

    if sys.platform != "linux":
        pytest.skip("Native C11 replay on Linux")
    script = HERE / "tidal_shape/three/settled.py"
    subprocess.run([sys.executable, "-IB", str(script)], check=True)


def test_three_observer_optics_and_five_frame_rank():
    run_path(str(HERE/"tidal_shape/optics.py"))["check"]()


def test_local_phase_calibration_and_variable_wait():
    run_path(str(HERE/"tidal_shape/echo.py"))["check"]()


def test_two_way_clock_bounds_and_missing_return_counts():
    run_path(str(HERE/"tidal_shape/loops/exchange.py"))["check"]()


def test_whole_receiver_and_returning_marks():
    run_path(str(HERE/"tidal_shape/loops/listener.py"))["check"]()


def test_optical_band_withheld_measurements():
    run_path(str(HERE/"tidal_shape/band.py"))["check"]()


def test_acknowledgement_entropy_slope():
    stock = (HERE/"source_cone_geometry/free_release/ow26_closure/retained_source"
             /"overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories"
             /"work_survey/fixed_guide/volume_slice/joint_records/paid_marks/two_jobs"
             /"intervals/held_reference/product/regional_cut/saturation")
    run_path(str(stock/"read.py"))["check"]()


def test_one_early_span_predicts_six_later_intervals():
    for name in ("anchor.py", "bypass.py"):
        run_path(str(HERE/"tidal_shape/loops"/name))["check"]()


def test_measured_section_at_fixed_work_volume():
    for name in ("reply_area/read.py", "reply_area/four/read.py"):
        run_path(str(HERE/"tidal_shape"/name))["check"]()


def test_prediction_from_two_shapes_and_one_ray():
    run_path(str(HERE/"tidal_shape/station.py"))["check"]()


def test_rotated_launches_and_clocks_shared_by_two_senders():
    for name in ("rotation.py", "prices.py"):
        run_path(str(HERE/"tidal_shape/loops"/name))["check"]()


def test_extra_input_and_held_return():
    for name in ("read.py", "reserve.py"):
        run_path(str(HERE/"tidal_shape/echo_feed"/name))["check"]()


def test_local_memory_and_the_range_of_a_receipt_ratio():
    run_path(str(HERE/"tidal_shape/loops/history.py"))["check"]()


def test_delivered_bit_and_comparison_on_one_release():
    run_path(str(HERE/"tidal_shape/loops/advance.py"))["check"]()


def test_receipt_transfer_and_enclosed_marks():
    for name in ("read.py", "marks.py"):
        run_path(str(HERE / "tidal_shape/loops/transfer" / name))["check"]()


def test_meeting_angles_and_pulse_predictions():
    run_path(str(HERE / "tidal_shape/sky_transport/sky.py"))["check"]()


def test_fixed_work_volume_and_two_entropy_readings():
    run_path(str(HERE / "tidal_shape/reply_area/endpoints/read.py"))["check"]()


def test_local_receipt_forecast_and_dispatch_decoding():
    for name in ("read.py", "wait.py", "relay.py"):
        run_path(str(HERE / "tidal_shape/loops/transfer/return" / name))["check"]()


def test_interleaved_turns_and_repeatable_travel():
    phase = HERE / "tidal_shape/loops/transfer/return/phase"
    for name in ("read.py", "flights/read.py"):
        run_path(str(phase / name))["check"]()


def test_two_independently_measured_grants():
    run_path(str(HERE / "tidal_shape/loops/transfer/return/phase/funds/read.py"))["check"]()


def test_return_with_both_source_books_hidden():
    run_path(str(HERE / "tidal_shape/loops/transfer/return/phase/funds/forecast/read.py"))["check"]()


def test_paid_volume_and_separate_report_times():
    for name in ("reply_area/extension", "work_reports"):
        run_path(str(HERE / "tidal_shape" / name / "read.py"))["check"]()


def test_return_with_matched_available_work():
    path = HERE / "tidal_shape/loops/transfer/return/phase/funds/forecast/contrast.py"
    run_path(str(path))["check"]()


def test_intake_clocks_and_the_unseen_receiver():
    path = HERE / "tidal_shape/loops/transfer/return/phase/funds/forecast"
    for name in ("ordering/read.py", "lag/read.py", "lag/chart.py", "lag/single.py"):
        run_path(str(path / name))["check"]()


def test_counts_and_last_exits():
    path = HERE / "tidal_shape/reply_area/four/turns/read.py"
    run_path(str(path))["check"]()


def test_entropy_at_matched_work_and_pair_counts():
    path = HERE / "tidal_shape/reply_area/four/turns"
    for name in ("entropy.py", "bias.py"):
        run_path(str(path / name))["check"]()


def test_two_surveys_on_one_release():
    path = HERE / "tidal_shape/reply_area/three"
    for name in ("read.py", "orbits.py", "surface.py"):
        run_path(str(path / name))["check"]()


def test_opposite_drive_and_phase_selection():
    path = HERE / "tidal_shape/reply_area/three/phases.py"
    run_path(str(path))["check"]()


def test_future_after_the_next_crossing():
    path = HERE / "tidal_shape/reply_area/three/future.py"
    run_path(str(path))["check"]()


def test_arbitrary_opening_and_local_balance():
    path = HERE / "tidal_shape/reply_area/three/balance.py"
    run_path(str(path))["check"]()


def test_three_nested_returns():
    path = HERE / "tidal_shape/reply_area/three/echo/read.py"
    run_path(str(path))["check"]()


def test_uniform_geometry():
    path = HERE / "tidal_shape/reply_area/three/closure/read.py"
    run_path(str(path))["check"]()


def test_crossing_clearance():
    path = HERE / "tidal_shape/reply_area/three/crossing_dates/clearance.py"
    run_path(str(path))["check"]()


def test_predict_unpooled_history():
    path = HERE / "tidal_shape/reply_area/three/closure/history.py"
    run_path(str(path))["check"]()


def test_pilot_receipt_rates():
    path = HERE / "tidal_shape/reply_area/three/echo/pilot/read.py"
    run_path(str(path))["check"]()


def test_hidden_price_prediction():
    path = HERE / "tidal_shape/reply_area/three/echo/hidden/read.py"
    run_path(str(path))["check"]()


def test_two_terminal_delay():
    path = HERE / "tidal_shape/reply_area/three/echo/ranges/read.py"
    run_path(str(path))["check"]()


def test_ring_prediction():
    path = HERE / "tidal_shape/reply_area/three/echo/ring/read.py"
    run_path(str(path))["check"]()


def test_matched_terminal_counts():
    run_path(str(HERE / "tidal_shape/reply_area/three/echo/ring/matched.py"))["check"]()


def test_remote_fourth_receipt():
    run_path(str(HERE.parent / "openRSI/switch/transit/intake/dial/stop.py"))["check"]()


def test_return_calibration_at_233():
    run_path(str(HERE.parent / "openRSI/switch/transit/intake/dial/fork/check.py"))["check"]()


def test_clock_ratios_in_one_purchase():
    path = HERE.parent / "openRSI/switch/transit/intake/dial/rates/check.py"
    run_path(str(path))["check"]()


def test_timing_at_110():
    path = HERE.parent / "openRSI/switch/transit/intake/dial/split/check.py"
    run_path(str(path))["check"]()


def test_clock_phase_bounds():
    path = HERE.parent / "openRSI/switch/transit/intake/dial/split/phase.py"
    run_path(str(path))["phase_limits"]()


def test_three_pulse_trains():
    path = HERE.parent / "openRSI/switch/transit/intake/dial/radar/check.py"
    run_path(str(path))["check"]()


def test_later_dispatches():
    path = HERE.parent / "openRSI/switch/transit/intake/dial/radar/dispatch.py"
    run_path(str(path))["check"]()


def test_flights_in_one_purchase():
    path = HERE.parent / "openRSI/switch/transit/intake/dial/radar/within.py"
    run_path(str(path))["check_purchase"]()


def test_tangential_visitor_and_weak_gravity():
    run_path(str(HERE/"tidal_shape/visitor.py"))["check"]()
