import json
from functools import reduce

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law
from . import collective, local
from .__main__ import RECEIPT, catalogue, joint_entries, local_entries, lookup


@pytest.fixture(scope="module")
def data():
    return json.loads(RECEIPT.read_text())


def test_reconstruct_without_the_preparation_key_and_recover_both_kinds_of_hidden_excitation(data):
    anonymous = {**data, **{k: {field: v for field, v in data[k].items() if field != "source_key"}
                            for k in ("local_survey", "joined_survey")}}
    assert catalogue(anonymous) == data["catalogue"]
    local_data = data["local_survey"]
    summary, listings = local_entries(local_data)
    for lot, key in local_data["source_key"].items():
        b, recipe = key["background"], key["source"]
        for method, entries in listings[lot].items():
            panels = local_data["archives"][lot][method]["panels"]
            if recipe == "at resolution":
                assert all("unresolved" in r["entry"] for r in entries)
                continue
            if recipe == "source off":
                assert all(r["entry"] == "uniform at survey resolution" for r in entries)
                continue
            if recipe == "internal erasure":
                assert [r["entry"] for r in entries] == ["within-sector excitation", "uniform at survey resolution"]
                continue
            expected = "within-sector excitation" if recipe.startswith("within") else ("sector excess" if b == 0 else "sector vacancy")
            predicted = law.mismatch(local.material(b, recipe), law.SECTORS[b] / 3)
            for panel, r in zip(panels, entries, strict=True):
                assert (panel["word"] == panel["reference_word"]) == recipe.startswith("within")
                assert r["entry"] == expected and r["port_in_common_chart"] == key["port_in_common_chart"]
                lo, hi = r["incident_interval"]
                assert lo <= predicted <= hi
    assert len(summary["unresolved_lots"]) == 2 and len(summary["changing_lots"]) == 1
    assert lookup(data, "s13")["observers"] == listings["S13"]
    with pytest.raises(ValueError):
        lookup(data, "missing")


def test_zero_launch_remains_uniform_for_any_recorded_setting_and_corrupted_reference_stays_unresolved(data):
    for edge in local.EDGES:
        for s in (0., .75, np.sqrt(2)):
            for block in law.SECTORS:
                np.testing.assert_allclose(law.channel(law.seam_kraus(edge, s), block / 3), block / 3, atol=1e-13)
    survey = data["local_survey"]
    panel = survey["archives"]["S13"]["port purity"]["panels"][0]
    corrupt = {**panel, "reference_plus_aa_bb_ab": [[local.SHOTS] * 3 for _ in local.SEAMS]}
    assert "unresolved" in local.locate(corrupt, "port purity", survey["comparisons"])["entry"]


def test_ternary_witness_matches_full_born_rule_and_every_proper_margin_has_a_classical_twin():
    rng = np.random.default_rng(889)
    for k in (2, 3, 4):
        size = 3**k
        enrolled = np.array([0, (size - 1) // 2, size - 1])
        pz = np.zeros((size, size))
        pz[enrolled, enrolled] = 1
        fourier = reduce(np.kron, [collective.FOURIER] * k)
        digits = np.array(np.unravel_index(np.arange(size), (3,) * k))
        detector = [np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0] for _ in range(k)]
        rotate = reduce(np.kron, detector)
        diagonal = pz / 3
        for phase in range(3):
            mask = digits.sum(axis=0) % 3 == phase
            pf = fourier[:, mask] @ fourier[:, mask].conj().T
            ket = np.zeros(size, complex)
            ket[enrolled] = collective.OMEGA ** (phase * np.arange(3)) / np.sqrt(3)
            rho = np.outer(ket, ket.conj())
            np.testing.assert_allclose(pz @ pf, rho, atol=1e-12)
            np.testing.assert_allclose(pf @ pz, rho, atol=1e-12)
            for missing in range(k):
                shape = (3,) * (2*k)
                marginal = np.trace((rho - diagonal).reshape(shape), axis1=missing, axis2=k+missing)
                np.testing.assert_allclose(marginal, 0, atol=1e-12)
            for vis in (0., .4, 1.):
                mixed = vis * rho + (1 - vis) * diagonal
                direct = (rotate @ mixed @ rotate.conj().T).diagonal().real
                np.testing.assert_allclose(collective.pattern_probabilities(detector, phase, vis), direct, atol=1e-12)
            # One forgotten projective measurement at a site erases just the inter-branch coherence.
            dephased = sum(rho * np.outer(digits[0] == t, digits[0] == t) for t in range(3))
            np.testing.assert_allclose(dephased, diagonal, atol=1e-12)


def test_two_independent_observers_certify_the_same_support_and_reject_the_controls(data):
    survey = data["joined_survey"]
    summary, findings = joint_entries(survey)
    assert not summary["undecided"]
    assert {len(r["ports"]) for r in summary["certified_groups"]} == set(range(2, 13))
    for lot, key in survey["source_key"].items():
        recipe = key["source"]
        for lab, observation in zip(survey["archives"][lot], findings[lot], strict=True):
            assert lab["sector_word"] == "0" * 12
            assert observation["ports_in_common_chart"] == key["ports_in_common_chart"]
            if recipe == "independent uniform":
                assert observation["entry"] == "no resolved group"
                assert lab["held"] is None
                continue
            held = lab["held"]
            assert sum(held["fourier_0_1_2_other"]) == sum(held["after_shuffling_one_trial_list"]) == collective.SHOTS
            assert held["z_all_equal"] == collective.SHOTS
            if recipe in ("coherent", "partial coherence"):
                phase = key["prepared_phase"]
                assert observation["certified_phases"] == [phase]
                assert observation["fidelity_intervals"][phase][0] > (.94 if recipe == "coherent" else .5)
                assert max(held["after_shuffling_one_trial_list"][:3]) / collective.SHOTS < .37
            else:
                assert observation["entry"] == "aligned ports, coherence unresolved"
                assert observation["certified_phases"] == []


def test_incomplete_alignment_and_refusals_are_kept():
    counts = [90 if edge in ((0, 1), (1, 2)) else 30 for edge in collective.PAIRS]
    assert collective.find_support(counts, 100, .03)[0] == "outside the single-group survey"
    counts[0] = 66
    assert collective.find_support(counts, 100, .03)[0] == "unresolved"
    tags = np.array([[0, 0], [1, 2], [1, -1], [3, 2], [1, 1]])
    assert collective.phase_counts(tags, [0, 1]) == [2, 0, 1, 2]
