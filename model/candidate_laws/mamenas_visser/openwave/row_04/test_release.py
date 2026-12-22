import json
from itertools import product

import numpy as np
import pytest

from . import __main__ as release


@pytest.fixture(scope="module")
def data():
    return release.run()


def test_archive_and_all_pairs_on_fresh_terminal_reads(data):
    assert data == json.loads(release.RECEIPT.read_text())
    assert data["local_kraus_checks"] == 180
    spatial = data["address_release"]
    pairs = [tuple(p) for p in spatial["two_exception_terminal_addresses"]]
    assert len(set(pairs)) == 66
    for row in spatial["panels"]:
        native = row["arms"]["registered"]
        assert native["all_pairs_address_return_range"] == native["all_30_initial_seams_adjacency_range"] == [1, 1]
        assert native["all_36_initial_nonseams_capture_range"] == [0, 0]
        for arm in row["arms"].values():
            assert arm["uniform_start_unconditional_adjacency"] == pytest.approx(5 / 11, abs=2e-9)
            for name in ("adjacent_launch_terminal", "separated_launch_terminal"):
                assert len(arm[name]["counts"]) == len(pairs)
                assert sum(arm[name]["counts"]) == release.SHOTS
        for bank, p in zip(native["single_constituent_terminal"], data["adjacent_launch"], strict=True):
            assert bank["counts"][p] == release.SHOTS
    one = spatial["panels"][1]["arms"]["quarter_swap"]
    assert one["adjacent_launch_original_address"] == pytest.approx(14 / 15)
    assert one["adjacent_launch_any_seam"] == pytest.approx(29 / 30)
    late = spatial["panels"][-1]["arms"]["quarter_swap"]
    assert late["adjacent_launch_original_address"] == pytest.approx(1 / 66)
    assert late["adjacent_launch_any_seam"] == pytest.approx(30 / 66)


def test_two_copy_witness_is_a_joint_local_instrument(data):
    # Explicitly permute the four qutrit factors to measure local SWAP signs.
    identity = np.eye(81)
    swap_a = identity.reshape(3, 3, 3, 3, 81).transpose(2, 1, 0, 3, 4).reshape(81, 81)
    swap_b = identity.reshape(3, 3, 3, 3, 81).transpose(0, 3, 2, 1, 4).reshape(81, 81)
    pair = np.eye(3).ravel() / np.sqrt(3)
    pure = np.outer(pair, pair)
    seen = data["two_copy_release"]
    for rho, outcome in ((pure, seen["panels"][3]["same_bookings"]),
                         (np.diag(pure.diagonal()), seen["classically_correlated_same_bookings"]),
                         (np.eye(9) / 9, seen["independent_same_bookings"])):
        both = np.kron(rho, rho)
        p = [np.trace(both @ (identity + i * swap_a) @ (identity + j * swap_b)) / 4
             for i, j in product((1, -1), repeat=2)]
        np.testing.assert_allclose(p, outcome["probabilities"], atol=1e-10)
    for row in seen["literal_histories"]:
        assert row["same_history_purity"] == 1 and row["one_port_purity"] == pytest.approx(1 / 3)
        assert row["different_history_overlap"] < .1
    last = seen["panels"][-1]
    at_150 = next(row for row in seen["panels"] if row["local_bookings"] == 150)
    assert at_150["fixed_axis_equal_label"] - at_150["fixed_axis_equal_without_commutator"] > .015
    assert 0 < seen["excess_sampling_radius_joint_99pct"] < .033
    for row in seen["panels"]:
        for arm in ("same_bookings", "independent_bookings", "sector_preserving_internal_erasure"):
            observed = row[arm]
            assert abs(observed["excess_from_draws"] - observed["purity_excess"]) < seen["excess_sampling_radius_joint_99pct"]
    for control in ("independent_bookings", "sector_preserving_internal_erasure"):
        assert last[control]["joint_sign_mean"] == pytest.approx(1 / 9, abs=1e-8)
    assert last["same_bookings"]["purity_excess"] == pytest.approx(2 / 3)
    assert last["fixed_axis_equal_label"] == pytest.approx(1 / 3)


def test_measured_pair_mismatch_and_the_additive_single_controls(data):
    cost = data["mismatch_cost"]
    expected = [0, 10 / 3, 10 / 3, 10 / 3, 16 / 3, 20 / 3]
    np.testing.assert_allclose([r["exact_sum"] for r in cost["stocks"]], expected, atol=1e-9)
    adjacent, separated = cost["pair_minus_singles"]
    assert adjacent["interval_joint_99pct"][0] < -4 / 3 < adjacent["interval_joint_99pct"][1] < 0
    assert separated["interval_joint_99pct"][0] < 0 < separated["interval_joint_99pct"][1]
