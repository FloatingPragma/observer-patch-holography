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
