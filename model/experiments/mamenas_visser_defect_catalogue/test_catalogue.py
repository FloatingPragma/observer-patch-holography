from collections import Counter
from itertools import combinations

import numpy as np
import pytest

from model.executable_model import rotations

from .__main__ import SHOTS, measure


@pytest.fixture(scope="module")
def catalogue():
    return measure()


def test_catalogue_covers_the_complete_protected_shape_space(catalogue):
    census = catalogue["sharp_cell"]
    assert census["total_words"] == 2**12
    assert census["proper_rotations"] == 60
    assert census["rotations_by_fixed_words"] == {16: 44, 64: 15, 4096: 1}
    assert census["protected_shapes"] == census["shapes"] == 96
    assert census["shapes_protected_under_arbitrary_endpoint_swaps"] == 4
    assert sum(row["orientations"] for row in catalogue["shapes"]) == census["total_words"]
    assert catalogue["local_kraus_audit"]["oriented_seams"] == 60
    assert catalogue["local_kraus_audit"]["fixed_single_port_effect_dimensions_at_contrasts_0_and_0_25"] == [2] * 12


def test_four_ports_are_needed_for_complete_resolution(catalogue):
    census = catalogue["sharp_cell"]
    assert [r["record_classes"] for r in census["hidden_orientation_apertures"]] == [13, 64, 82, 96]
    witness = census["four_port_witness"]
    a, b = witness["words"]
    for aperture in combinations(range(12), 3):
        banks = [Counter(tuple(stock[turn[port]] for port in aperture) for turn in rotations()) for stock in (a, b)]
        assert banks[0] == banks[1]
    for chart in witness["deciding_port_banks"]:
        assert [sum(counts.values()) for counts in chart["counts"]] == [60, 60]
        assert [counts.get("1111", 0) for counts in chart["counts"]] == [2, 0]


def test_two_equal_mismatch_pairs_keep_their_distances(catalogue):
    records = catalogue["two_distance_records"]
    assert [record["sum_of_squared_mismatches"] for record in records] == ["20/3", "20/3"]
    assert [record["distance"] for record in records] == [2, 3]
    assert all(bank["original_word_read"]["hits"] == SHOTS for record in records for bank in record["charts"])


def test_position_transfer_has_a_native_interval_echo_control(catalogue):
    result = catalogue["position_transfer"]
    for key, chance in (
        ("mamenas_visser_record", 0.),
        ("swap_control_record", .25),
        ("interval_echo_record", .5),
    ):
        bank = result[key]
        assert sum(record["count"] for record in bank.values()) == SHOTS
        assert bank["01"]["probability"] == chance
        assert abs(bank["01"]["count"] / SHOTS - chance) < .01


def test_phase_is_read_at_source_without_native_transfer(catalogue):
    comparison = catalogue["phase_transfer"]
    first, second = comparison["cohorts"]
    difference = first["source_quadrature"]["probability"] - second["source_quadrature"]["probability"]
    assert difference == pytest.approx(np.sin(comparison["phase_per_contact"]), abs=2e-12)
    for launch in (first, second):
        assert launch["receiver_quadrature"]["probability"] == pytest.approx(1/3, abs=1e-12)
    assert abs(first["receiver_quadrature"]["hits"] - second["receiver_quadrature"]["hits"]) / SHOTS < .01
    control_gain = first["receiver_quadrature_with_swap"]["probability"] - second["receiver_quadrature_with_swap"]["probability"]
    assert control_gain == pytest.approx(difference / 4, abs=2e-12)
