import sys
from math import sqrt

import pytest

from . import local_extension as experiment


def test_cartesian_pair_counts_and_local_deterministic_extrema():
    result = experiment.prediction()
    for axes, counts in result["instructions"].items():
        expected = [0, 4, 4, 0] if axes[0] == axes[1] else [2] * 4
        assert counts == expected
        assert result["independent_partners"][axes] == [16] * 4
        if axes[0] == axes[1]:
            assert result["same_sign_partners"][axes] == [4, 0, 0, 4]
    assert result["deterministic_bell_scores"] == {-2: 8, 2: 8}


def test_three_copy_parity_can_vary_with_all_nine_single_pair_laws_fixed():
    first, second = experiment.prediction()["four_word_cartesian_extensions"].values()
    assert set(first).isdisjoint(second) and len(first) == len(second) == 4
    assert experiment.cartesian_counts((c, c ^ 7) for c in first) == experiment.cartesian_counts(
        (c, c ^ 7) for c in second)
    tied = experiment.cartesian_counts([(0, 7), (7, 0)])
    assert tied["XX"] == tied["XY"] == [0, 1, 1, 0]
    assert experiment.prediction()["instructions"]["XY"] == [2] * 4


def test_best_tilted_detector_pair_retains_all_four_sign_bins_at_each_setting():
    result = experiment.tilted_distance()
    assert result["right_lookup_pairs"] == 256**2
    assert result["optimal_pairs"] == 16
    assert result["minimum_worst_setting_tv"] == pytest.approx((sqrt(2) - 1) / 4)
    for b, tables in enumerate(result["counts_in_B_then_A_order"]):
        for a, counts in enumerate(tables):
            assert counts == ([1, 3, 3, 1] if a == b == 1 else [3, 1, 1, 3])
    with pytest.raises(ValueError):
        experiment.lookup_counts(256)


@pytest.mark.parametrize("pairs", ([], [(1, True)], [(0, 8)], [(0,)], [(0, 7, 0)]))
def test_reject_invalid_ternary_axis_words(pairs):
    with pytest.raises(ValueError):
        experiment.cartesian_counts(pairs)


@pytest.mark.skipif(sys.platform == "win32", reason="the deposited C++ kernel uses POSIX mmap")
def test_released_service_refusal_and_full_stock_flight():
    result = experiment.native_probe()
    assert result["conditional_bookings"] == {"quiet": 878, "strict": 256, "refused": 441}
    assert result["strict_words_by_phase_and_order"] == {
        f"{phase}/{order}": list(range(8))
        for phase in ("primary", "repeat")
        for order in ("0-6", "6-0")
    }


def test_forged_delivery_with_the_same_terminal_marginals_is_rejected():
    def replace_by_same_word(seed, left, right, phase, observed):
        # A uniformly sampled card copied to both weak endpoints has the
        # correct single-station marginals; equality violates pair delivery.
        observed[:] = (22, 4, 0, 2, 0, 2, 1, 1, 0, 2, 0, 2)

    with pytest.raises(ArithmeticError, match="terminal reading"):
        experiment._check_booking(replace_by_same_word, 0, (6, 0), (0, 0), 0)
