"""Standalone comparisons of delivered clocks and measured directions."""

from pathlib import Path
from runpy import run_path

SWITCH = Path(__file__).parent / "openRSI/switch"
RACE = run_path(str(SWITCH / "race.py"))["RACE"]
ARRIVAL = SWITCH / "transit/intake/dial/radar/inquiry/arrival"


def test_work_angle_and_transferred_clocks():
    run_path(str(RACE / "sight.py"))["check"]()


def test_delivery_totals_at_18():
    run_path(str(RACE / "bracket.py"))["check"]()


def test_waits_at_23():
    run_path(str(ARRIVAL / "waits.py"))["check"]()


def test_reply_direction_and_entropy_rate():
    path = (
        Path(__file__).parent
        / "experiments/source_cone_geometry/free_release/ow26_closure"
        / "enclosed_current/free_path/source_cycle/order_entropy/region"
        / "recurrent/clocked_sky/boundary_capacity/area_reading"
        / "survey_geometry/modular_cost/reverse_clock.py"
    )
    run_path(str(path))["check"]()


def test_outgoing_clock_bounds_across_all_intake_orders():
    run_path(str(ARRIVAL / "outgoing.py"))["check"]()


def test_paid_request_and_ninth_receipt_under_all_registrations():
    run_path(str(ARRIVAL / "eighth.py"))["check"]()


def test_identical_sender_history_and_receiver_wait_bound():
    run_path(str(ARRIVAL / "fifth.py"))["check"]()


def test_marked_return_and_local_ratios():
    assert run_path(str(RACE / "radar.py"))["check"]() == 5
    run_path(str(RACE / "turns.py"))["main"]()
    run_path(str(RACE / "balance.py"))["check"]()


def test_gateway_clocks_on_the_same_paths():
    # Each script starts its own replay. Some pass a verifier to a shared driver.
    for name in ("gateways.py", "tariffs.py", "transfer_clock.py", "full_clock.py", "curvature.py", "single.py"):
        run_path(str(RACE / name), run_name="__main__")


def test_two_clocks_with_five_comparisons_and_two_followups():
    run_path(str(RACE / "third.py"))["check"]()


def test_repeatable_turns_and_variable_handling_on_one_train():
    path = Path(__file__).parent / "openwave/ordinary/turns/thirty.py"
    run_path(str(path))["check"]()


def test_direct_turnaround_and_two_complete_timing_controls():
    run_path(str(ARRIVAL / "turnaround.py"))["check"]()


def test_direct_delivery_and_order_reversals_on_each_book():
    run_path(str(ARRIVAL / "ratio.py"))["check"]()


def test_transferable_clock_on_the_three_continuing_preparations():
    run_path(str(RACE / "separate.py"))["main"]()
    run_path(str(RACE / "transfer_order.py"))["check"]()


def test_peer_registration_glues_the_full_record():
    run_path(str(RACE / "registered/read.py"))["check"]()


def test_clock_table_on_all_short_releases():
    run_path(str(RACE / "peer/short.py"))["check"](RACE)


def test_independent_turn_threshold():
    run_path(str(ARRIVAL / "turn_limits.py"))["check"]()


def test_three_launches_and_paired_predictions():
    run_path(str(RACE / "rotation/read.py"))["check"]()
    run_path(str(RACE / "rotation/check_follow.py"))["check"]()


def test_returning_clock_windows():
    run_path(str(ARRIVAL / "returning/read.py"))["check"]()


def test_passive_reports_and_interval_spread():
    for name in ("receipts.py", "window.py", "last_issue.py", "spread.py"):
        run_path(str(RACE / name))["main" if name == "spread.py" else "check"]()


def test_all_serial_receipt_gaps():
    run_path(str(RACE / "rotation/extended/read.py"))["check"]()


def test_crossed_payments_and_foreign_credit():
    run_path(str(RACE / "rotation/overlap/read.py"))["check"]()


def test_funded_past_and_enabled_issue():
    run_path(str(RACE / "parallel/read.py"))["check"]()


def test_isolated_recoil_at_measured_balance():
    work = next(p for p in RACE.parents if p.name == "work_chart")
    src = work / "turnaround/interval_clocks/carried_source"
    run_path(str(src / "exterior_balance/recoil/read.py"))["check"]()


def test_sponsor_recovery_and_proper_time():
    pulse = Path(__file__).parent / (
        "experiments/tidal_shape/reply_area/three/echo/ring/pitch/"
        "transfer/list/click/arms/twins/exchange/pulse_clock"
    )
    run_path(str(pulse / "read.py"))["check"]()


def test_repeated_pilots_and_post_recoil_receipt():
    work = next(p for p in RACE.parents if p.name == "work_chart")
    base = work / "turnaround/interval_clocks/carried_source/exterior_balance"
    run_path(str(base / "recoil/pilots/read.py"))["check"]()


def test_price_mode_and_flight_cycles():
    panel = Path(__file__).parent / (
        "experiments/collective_current/phase_transport/half_rate/independent_time/flight"
    )
    for name in ("read.py", "jobs.py"):
        run_path(str(panel / name))["check"]()


def test_three_echo_prices_and_recoil():
    work = next(p for p in RACE.parents if p.name == "work_chart")
    base = work / "turnaround/interval_clocks/carried_source/exterior_balance"
    for path in ("recoil/nested/read.py", "three_readers/range/read.py"):
        run_path(str(base / path))["check"]()


def test_passive_recoil_excursions():
    work = next(p for p in RACE.parents if p.name == "work_chart")
    base = work / "turnaround/interval_clocks/carried_source/exterior_balance"
    run_path(str(base / "recoil/after16/read.py"))["check"]()


def test_wider_arrival_comparison():
    base = Path(__file__).parent / (
        "experiments/collective_current/phase_transport/half_rate/independent_time"
    )
    run_path(str(base / "paired_arrival/read.py"))["check"]()


def test_source_receipt_at_248():
    work = next(p for p in RACE.parents if p.name == "work_chart")
    base = work / "turnaround/interval_clocks/carried_source/exterior_balance"
    run_path(str(base / "three_readers/origin/read.py"))["check"]()


def test_overlap_and_arrival_panels():
    base = Path(__file__).parent / (
        "experiments/cut_variance/nested_sources/annular_balance/"
        "regional_algebra/stock/reference/sector/free_arrival/overlap"
    )
    for name in ("read.py", "local.py", "exterior.py"):
        run_path(str(base / name))["check"]()


def test_independent_exterior_payment():
    base = Path(__file__).parent / (
        "experiments/cut_variance/nested_sources/annular_balance/"
        "regional_algebra/stock/reference/sector/free_arrival/overlap/environment"
    )
    run_path(str(base / "read.py"))["check"]()


def test_registration_error_floor():
    base = Path(__file__).parent / "experiments/tidal_shape/registration"
    run_path(str(base / "bound.py"))["check"]()


def test_receipt_crossings():
    base = Path(__file__).parent / "experiments/tidal_shape/registration"
    run_path(str(base / "crossings.py"))["check"]()


def test_paired_local_entropy():
    base = Path(__file__).parent / "experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment"
    run_path(str(base / "pair/pair.py"))["check"]()
    run_path(str(base / "delivered/read.py"))["check"]()


def test_boundary_partition():
    base = Path(__file__).parent / "experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/rim"
    run_path(str(base / "read.py"))["check"]()


def test_unmarked_regional_flight():
    base = Path(__file__).parent / "experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/flight"
    run_path(str(base / "read.py"))["check"]()


def test_independent_trip_response():
    base = Path(__file__).parent / "experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/flight"
    run_path(str(base / "separate.py"))["check"]()


def test_isolated_exterior():
    base = Path(__file__).parent / "experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/isolated"
    run_path(str(base / "exchange.py"))["check"](base.parent)
    run_path(str(base / "read.py"))["check"]()


def test_bearing_track():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "bearing.py"))["check"]()
    run_path(str(base / "track.py"))["check"]()


def test_pulse_windows():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "focus.py"))["check"]()


def test_three_receipt_clocks():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "dates.py"))["check"]()


def test_changed_grant_clock():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "grant.py"))["check"]()


def test_unknown_launch_speed():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "velocity.py"))["check"]()


def test_three_clock_joint():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "joint.py"))["check"]()


def test_prompt_normal_release():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "normal.py"))["check"]()


def test_closed_voltage_response():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "voltage.py"))["check"]()


def test_enclosed_destinations():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky"
    run_path(str(base / "triple.py"))["check"]()


def test_clock_comparison_on_reordered_grants():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky/clocks"
    run_path(str(base / "read.py"))["check"]()


def test_costs_of_two_enclosed_issue_chains():
    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky/clocks"
    run_path(str(base / "chains.py"))["check"]()


def test_clock_comparison_controls():
    import pytest

    base = Path(__file__).parent / "experiments/tidal_shape/registration/sky/clocks"
    read = run_path(str(base / "read.py"))
    order = read["Order"]
    with pytest.raises(AssertionError):
        order({19: (-8,), 8: ()})  # lost receipt
    with pytest.raises(AssertionError, match="cycle"):
        order({19: (8, -8), 8: (19, -19)})
    graph = order({19: (-8, 8), 8: (19, -19)})
    assert graph.windows([0, 1]) == [(0, 0), (1, 1), (0, 1), (0, 1)]
    with pytest.raises(AssertionError, match="inconsistent order"):
        graph.extend({0: 1, 3: 1})
    linear = [(2 * i, 2 * i + 2) for i in range(10)]
    assert not read["incompatible"](linear)
    assert not read["descending"](linear, 2, 1)
    with pytest.raises(AssertionError, match="dense run"):
        read["dense"](linear)
    with pytest.raises(AssertionError, match="transverse slope"):
        run_path(str(base / "duration.py"))["duration"]([(0, 1), (190, 191)])
