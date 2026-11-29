import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law

from . import observer_histories as study


@pytest.fixture(scope="module")
def result():
    return json.loads(study.RECEIPT.read_text())


def test_the_two_actual_reference_sets_measure_the_same_invariant_on_mixed_inputs():
    rng = np.random.default_rng(8123)
    circular, axes = (study.reference_stocks(inst) for inst in study.PROBES)
    assert len(axes) == len(circular) == 6
    for rank in (1, 2, 3):
        amplitudes = rng.normal(size=(3, rank)) + 1j * rng.normal(size=(3, rank))
        rho = np.zeros((6, 6), dtype=complex)
        gram = amplitudes @ amplitudes.conj().T
        rho[3:, 3:] = gram / np.trace(gram)
        j = law.probability(rho, rho.conj())
        for edge in study.EDGES[:12]:
            rho = law.channel(law.seam_kraus(edge, rng.uniform(0, np.sqrt(2))), rho)
            t = law.probability(rho, rho)
            h = np.array([law.probability(rho, ref) for ref in circular])
            v = h[::2] - h[1::2]
            real_overlaps = [law.probability(rho, ref) for ref in axes]
            assert t - v @ v == pytest.approx(j, abs=2e-12)
            assert 15 * np.mean(np.square(real_overlaps)) - 1 - t == pytest.approx(j, abs=2e-12)


def test_passive_records_of_all_pure_single_defects_have_identical_conditional_laws():
    rng = np.random.default_rng(945)
    starts, _ = study.preparations(rng)
    background = law.SECTORS[0] / 3
    for name in ("circular plus", "circular minus", "ellipse one half", "linear x"):
        rho = starts[name]
        for edge in study.EDGES:
            rho = law.channel(law.seam_kraus(edge, rng.uniform(0, np.sqrt(2))), rho)
            means = [law.probability(a, b) for a, b in ((rho, rho), (background, background), (rho, background))]
            np.testing.assert_allclose(means, [1., 1 / 3, 0.], atol=2e-12)
            assert law.probability(rho, law.SECTORS[1]) == pytest.approx(1.)


def test_blind_observers_recover_the_same_groups_and_all_calibrated_values(result):
    key = result["preparations_after_decoding"]
    observations = result["observer_records"]
    sources, _ = study.preparations(np.random.default_rng(1200))
    assert set(result["cross_observer_verdicts"].values()) == {"agree within resolution"}
    assert len(key) == 13
    expected = {frozenset(group) for group in (
        ["source off"], ["axis outcome forgotten", "equal circular mixture"], ["ellipse one quarter"],
        ["axis refusal committed", "linear z", "axis click committed", "linear x"],
        ["circular plus", "circular minus"], ["ellipse one half"], ["uniform triplet"], ["ellipse three quarters"])}
    for instrument in study.PROBES:
        decoded = {}
        for lot, history in observations[instrument].items():
            assert len(history["bookings_edge_aa_bb_ab"]) == 150
            rows = [study.decode_reading(panel, instrument, result["shots_per_reference_bank"],
                                         result["number_of_estimates_bounded_above_by"]) for panel in history["readings"]]
            decoded[lot] = study.join_readings(rows)
            assert decoded[lot] == result["decoded_intervals"][instrument][lot]["history"]
            if key[lot] == "source off":
                assert decoded[lot]["track"] == "empty"
                continue
            rho = sources[key[lot]]
            for entry in rows:
                for field, exact in (("purity", law.probability(rho, rho)),
                                     ("polarization", law.probability(rho, rho.conj()))):
                    lo, hi = entry[field]
                    assert lo - 1e-12 <= exact <= hi + 1e-12
        table = study.classify(decoded)
        assert table == result["independent_classifications"][instrument]
        assert {frozenset(key[lot] for lot in group) for group in table["groups"]} == expected
    for reports in result["decoded_intervals"].values():
        assert reports["erasure_control"]["history"]["track"] == "one retained address"
        assert reports["erasure_control"]["over_time"] == "resolved difference"
        assert all(reports[lot]["over_time"] == "agree within resolution" for lot in key)
    # Even deleting the stored conclusions leaves the normal catalogue reader operational.
    raw = {k: v for k, v in result.items()
           if k not in ("decoded_intervals", "independent_classifications", "cross_observer_verdicts")}
    assert len(study.catalogue_entries(raw)["groups_in_these_supplied_lots"]) == 8


def test_uncertainty_keeps_close_or_overlapping_alternatives_open():
    def record(lo, hi):
        return {"track": "one retained address", "purity": [.999, 1.], "polarization": [lo, hi]}

    a, b, c = record(0., .01), record(.08, .09), record(.16, .17)
    assert study.compare(a, b) == study.compare(b, c) == "agree within resolution"
    assert study.compare(a, c) == "resolved difference"
    assert study.classify({"a": a, "b": b, "c": c})["groups"] is None
    assert study.compare(a, record(.08, .12)) == "undecided"
    assert study.join_readings([{"sector_word": "10"}, {"sector_word": "01"}])["track"] == "sector word changed"


def test_committed_signs_and_trial_join_refer_to_the_same_material(result):
    assert sum(result["axis_filter_first_read_counts"].values()) == study.PROBE_SHOTS
    for name, labs in result["aligned_handed_readings"].items():
        for lab in labs:
            for lo, hi in lab["signed_intervals"]:
                assert (lo > .99 and hi == 1) if name == "circular plus" else (lo == -1 and hi < -.99)
    archives = result["pair_sign_archives"]
    for record in archives.values():
        original, shuffled = [np.array(record[key]).reshape(2, 2) for key in ("joined_counts", "shuffled_counts")]
        for axis in (0, 1):
            np.testing.assert_array_equal(original.sum(axis), shuffled.sum(axis))
    assert archives["shared entangled source"]["joined_witness"] > .63
    assert archives["shared entangled source"]["shuffled_witness"] < -.19
    assert abs(archives["classically correlated source"]["joined_witness"]) < .02
