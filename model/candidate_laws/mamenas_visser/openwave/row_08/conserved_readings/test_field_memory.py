import numpy as np
import pytest

from . import field_memory as memory


@pytest.fixture(scope="module")
def records():
    return memory.run()


def test_source_and_independent_meter(records):
    for lab in records["stations"].values():
        g0, g1 = lab["ground_postings"]
        assert 1.2182 < g0["ideal_contrast"] < 1.2183
        assert g1["ideal_contrast"] == pytest.approx(np.sqrt(1.5))
        assert g0["minus_probabilities"][2] < .5 == g1["minus_probabilities"][2]
        assert lab["fixed_posting_effect_residual"] < 3e-12
        even, odd = lab["code_pointer_laws"]
        assert even[-1] < 1e-10
        assert .00018 < odd[-1] < .00020


def test_order_duration_and_replayed_postings(records):
    for station in records["summary"].values():
        for visits, first, second in ((3, .76465, .76958), (6, .66188, .64789)):
            ordered = f"{visits}/ordered hosts/"
            reversed_pair = f"{visits}/reversed stocks/"
            assert station[ordered + "left only"]["sharp_odd"] == pytest.approx(first, abs=1e-5)
            assert station[reversed_pair + "left only"]["sharp_odd"] == pytest.approx(second, abs=1e-5)
            for label in ("separate ends", "common marked setting", "replayed left posting", "parked"):
                for key in ("sharp_odd", "coded_odd", "outside_code"):
                    assert station[ordered + label][key] == pytest.approx(station[reversed_pair + label][key])
            assert station[ordered + "parked"]["sharp_odd"] < 1e-25
            assert station[ordered + "common marked setting"]["sharp_odd"] < 1e-25
            assert station[ordered + "separate ends"]["coded_odd"] > 4e-5
            assert station[ordered + "separate ends"]["outside_code"] > .01
            assert station[ordered + "replayed left posting"]["coded_odd"] > .60


def test_original_starts_collision_and_bypass(records):
    check = records["parked_field_check"]
    assert check["lossless_source_effect_error"] < 2e-12
    assert (check["sorting_route_accepted_rank"], check["sorting_route_failure_rank"]) == (9, 27)
    for lab in records["stations"].values():
        for label, offer in lab["offers"].items():
            field = offer["field_code_and_parity"]
            collision, bypass = offer["collision"], offer["collision bypass"]
            np.testing.assert_allclose(collision["source_sign_and_word_given_enrollment"], [.25] * 4, atol=1e-12)
            bypass_word = [0, 1] if "reversed stocks" in label else [1, 0]
            assert bypass["source_sign_and_word_given_enrollment"] == bypass_word
            assert collision["terminal_given_enrollment"] == bypass["terminal_given_enrollment"]
            for arm in (collision, bypass):
                counts = np.asarray(arm["original_start_counts"])
                assert counts.shape == (len(arm["source_sign_and_word_given_enrollment"]), 14)
                assert sum(arm["initial_refusals"]) + counts.sum() == records["originals_per_arm"]
                p = np.asarray(arm["terminal_given_enrollment"])
                np.testing.assert_allclose([sum(p[:6]), sum(p[6:12]), *p[12:]], field, atol=1e-12, rtol=0)
                # Code-qualified odd events and unqualified odd outcomes are separate bins.
                for block, probabilities in zip((p[:6], p[6:12]), lab["code_pointer_laws"], strict=True):
                    np.testing.assert_allclose(block, sum(block) * np.asarray(probabilities), atol=1e-12, rtol=0)
