import gzip
import json
import math

import numpy as np
import pytest

from . import placement_work as placement
from .order_information import compare_orders


@pytest.fixture(scope="module")
def readings():
    return placement.run()


def test_complete_fringe_and_work_controls_on_both_sources(readings):
    holds = readings["calibration"]
    for arm, sign in (("source_held", 1), ("return_held", -1), ("both_held", 0)):
        d = sign * (0.8804367060311744 - 0.3362968967609091)
        assert holds[arm]["placement_gap"] == pytest.approx(d, abs=1e-12)
        np.testing.assert_allclose(holds[arm]["optimal_flux_defect_per_sign"], abs(d)/2, atol=1e-12)
    assert 0.2683 < readings["simultaneous_99_one_end_residual_floor"] < 0.2721
    expected_moves = (524588, 524560)
    for moves, station in zip(expected_moves, readings["stations"], strict=True):
        assert station["native_placement_and_shelf_counts"] == [placement.SHOTS - moves, moves, 0, 0]
        assert tuple(station["sources"]) == placement.SOURCES
        for case in station["sources"].values():
            assert 0 < case["cold_herald_counts"][-1] < placement.SHOTS
            sign_intervals = case["intervals"]
            for name in ("spectator_clear", "spectator_marked", "return_held", "both_held"):
                arm = "source_held" if name.startswith("spectator") else name
                assert all(low <= holds[arm]["placement_gap"] <= high for low, high in sign_intervals[name])
            assert sign_intervals["intermediate_address"] == [None, None]
            for name, pulse in case["supplied_work_pulse"].items():
                for leg in pulse["legs"].values():
                    if name == "matched":
                        assert abs(leg["switching_work"]) < .005
                    else:
                        assert .63 < abs(leg["switching_work"]) < .65


def test_bounded_work_record_tradeoff_includes_weak_and_sharp_signs():
    # The binary readout assigning its upper endpoint to every positive
    # difference achieves width times total variation. Center its residual
    # on the two inputs to attain the mean-balance floor.
    gap, width, wrong = .75, .6, .1
    for error in (0., wrong):
        weak = compare_orders(error, error)["weak"]
        rows = np.asarray(weak["sign_left_right_source"]).reshape(-1, 2)
        upper = rows[:, 0] > rows[:, 1]
        delivered = width * rows[upper].sum(axis=0)
        gap_delivered = delivered[0] - delivered[1]
        assert gap_delivered == pytest.approx(width * weak["distance"])
        assert placement.balance_floor(gap, width, error, error) == pytest.approx((gap - gap_delivered)/2)
    assert placement.balance_floor(gap, 4., .5, .5) == 0.
    for g, w in ((math.nan, width), (gap, math.inf), (gap, -.1)):
        with pytest.raises(ValueError):
            placement.balance_floor(g, w)


def test_changed_fringe_or_denominator_fails():
    for bad in ([0, 0], [placement.SHOTS, placement.SHOTS], [True, 1], [1, -1], [0, 1, 2]):
        with pytest.raises(ValueError):
            placement.read_phase({"quadrature_hits": bad}, .544)
    with pytest.raises(ValueError):
        placement.valid_counts([123, 456], 2, partition=True)


def test_conditional_clocks_require_double_heralds_and_the_native_sign_law():
    hits = [placement.SHOTS - 1, 0, 0, 1]
    archive = json.loads(gzip.decompress(placement.RECEIPT.read_bytes()))
    labels = archive["stations"][0]["held_cold_heralds"][0]["herald_order"]
    with pytest.raises(ValueError, match="labels or order"):
        placement.cold_herald({"herald_order": labels[::-1], "hits": hits})
    with pytest.raises(ValueError, match="passed both heralds"):
        placement.cold_herald({"herald_order": labels, "hits": [0, 0, placement.SHOTS, 0]})
    with pytest.raises(ValueError, match="fair native sign"):
        placement.check_sign_hits([placement.SHOTS // 4, 3 * placement.SHOTS // 4])


def test_zero_phase_requires_a_finite_gap_on_the_declared_clock_branch():
    zero_phase = {"quadrature_hits": [placement.SHOTS, placement.SHOTS // 2]}
    low, high = placement.read_phase(zero_phase, 0., 1.)
    assert low < 0 < high
    for gap in (math.nan, math.inf, -math.inf, 2 * math.pi, -2 * math.pi):
        with pytest.raises(ValueError, match="principal clock branch"):
            placement.read_phase(zero_phase, gap, 1.)
    for dwell in (0., -1., math.inf, math.nan):
        with pytest.raises(ValueError, match="finite positive exposure"):
            placement.read_phase(zero_phase, 0., dwell)


@pytest.fixture
def meters():
    archive = json.loads(gzip.decompress(placement.RECEIPT.read_bytes()))
    return archive["stations"][0]["comparisons"][placement.SOURCES[0]]["work_meter"]


def test_an_idle_detuned_pulse_fails_even_with_balanced_switch_readings(meters):
    shots = placement.SHOTS
    legs = meters["upper_clear"]["legs"]
    for name, idle_counts in (("charge_out_work_in", [shots, 0]), ("charge_in_work_out", [0, shots])):
        legs[name]["joint_cold_slots_and_work_counts"] = idle_counts
        legs[name]["switching_work"].update(hits=shots // 2, reading=0.)
    _, spacings = placement.cold_calibration()
    with pytest.raises(ValueError, match="transfer disagrees"):
        placement.work_controls(meters, spacings)


def test_work_controls_bind_the_shelf_gap_and_exit_rung(meters):
    _, spacings = placement.cold_calibration()
    entry = meters["upper_clear"]
    entry["clear_rungs_at_work_exit"] = 1
    with pytest.raises(ValueError, match="exit rung"):
        placement.work_controls(meters, spacings)
    entry["clear_rungs_at_work_exit"] = 2
    entry["work_gap"] = meters["matched"]["work_gap"]
    with pytest.raises(AssertionError):
        placement.work_controls(meters, spacings)
