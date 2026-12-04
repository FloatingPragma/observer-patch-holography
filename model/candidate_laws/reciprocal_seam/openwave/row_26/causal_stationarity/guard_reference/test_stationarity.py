from itertools import product
from math import isclose, log

import pytest

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference import stationarity as s


@pytest.mark.parametrize("line_end", [b"\n", b"\r\n"])
def test_complete_receipt_on_both_checkout_formats(tmp_path, monkeypatch, line_end):
    receipt = s.HERE / "stationarity.json"
    original = (s.HERE / "camera.json").read_bytes().replace(b"\r\n", b"\n")
    (tmp_path / "camera.json").write_bytes(original.replace(b"\n", line_end))
    monkeypatch.setattr(s, "HERE", tmp_path)
    assert matches(receipt, s.report())


def test_all_guard_menus_on_short_paths():
    for r in range(5):
        schedule, births = s.path_schedule(r)
        for quiet in product((False, True), repeat=r + 1):
            reported = {i: False for i, watched in enumerate(quiet) if watched}
            for q in (1, 5):
                measured = s.measure(schedule, births, reported, prior=(1, q, 1))
                same, opposite = s.path_counts(r, q, quiet[1:-1])
                assert measured == {"weights": [same, opposite, opposite, same], "denominator": (q + 2)**(r + 4)}
                assert same - opposite == 1


def test_entropy_derivatives_against_reweighting_the_observed_opening_words():
    source = s.camera_gradients()
    assert source["distinct_words_by_sign"] == [4, 2, 2, 4]
    assert source["native_weights_by_sign"] == [36, 30, 30, 36]
    terms = source["derivative_nats_per_unit_increase_of_agreement_as_log_prime_coefficients"]
    assert terms == {
        "signed_birth_word": {"2": "-1", "3": "-1", "5": "1"},
        "uniform_visible_words_within_sign": {"3": "-1", "5": "1"},
        "native_visible_words_within_sign": {"5": "1/6"},
        "equiprobable_seven_slot_refinement": {},
    }

    def entropy(x):
        probabilities = []
        for w in source["accepted_openings"]:
            same = w["birth_word"] in ("00", "11")
            probabilities.append(w["preparation_weight"] * (x / 72 if same else (1-x) / 60))
        assert isclose(sum(probabilities), 1)
        return -sum(p * log(p) for p in probabilities)

    step = 1e-5
    slope = (entropy(6/11 + step) - entropy(6/11 - step)) / (2 * step)
    assert isclose(slope, log(5)/6, abs_tol=1e-9)
