from itertools import permutations, product
import json

import numpy as np
import pytest

from . import colour_and_nucleons as study
from .__main__ import RECEIPT, lookup


@pytest.fixture(scope="module")
def record():
    return json.loads(RECEIPT.read_text())


def test_local_bases_reconstruct_complex_pair_operators_and_three_body_sign():
    identity = np.eye(9)
    swap = identity.reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    equal = sum(np.kron(p, p) for m in study.AXES for p in (study.density(z) for z in m.T))
    np.testing.assert_allclose(equal, identity + swap, atol=2e-14)
    modes = study.pair_modes()
    basis = np.array(list(modes.values()))
    np.testing.assert_allclose(basis @ basis.conj().T, identity, atol=2e-14)
    weights = study.pair_weights()
    rng = np.random.default_rng(173)
    raw = rng.normal(size=(9, 9)) + 1j * rng.normal(size=(9, 9))
    rho = raw @ raw.conj().T
    rho /= np.trace(rho)
    bases = [np.kron(a, b) for a, b in product(study.AXES, repeat=2)]
    probabilities = np.array([(m.conj().T @ rho @ m).diagonal().real for m in bases])
    for name, v in modes.items():
        assert np.sum(weights[name] * probabilities) == pytest.approx(np.vdot(v, rho @ v).real)
    ops = {perm: np.eye(27).reshape((3,)*6).transpose((*perm, 3, 4, 5)).reshape(27, 27)
           for perm in permutations(range(3))}
    sym = sum(ops.values()) / 6
    anti = sum(np.linalg.det(np.eye(3)[list(perm)]) * v for perm, v in ops.items()) / 6
    np.testing.assert_allclose(anti, study.density(study.determinant()), atol=2e-14)
    np.testing.assert_allclose(3*(sym - anti), ops[(1, 0, 2)] + ops[(2, 1, 0)] + ops[(0, 2, 1)])
    for site in range(3):
        z = np.moveaxis(study.determinant().reshape(3, 3, 3), site, 0).reshape(3, 9)
        np.testing.assert_allclose(z @ z.T, np.eye(3)/3, atol=1e-14)


def test_anonymous_pair_reports_recover_all_eight_and_distinguish_the_representations(record):
    data = record["colour_and_nucleon_readings"]["two_triplet_modes"]
    assert data["oriented_seams_checked"] == 60
    assert data["maximum_between_sector_probability_rounded_up"] < 1e-12
    weights = study.pair_weights()
    for lot, labs in data["archives"].items():
        key = data["source_key"][lot]
        expected = {"fundamental and conjugate": ["g5"], "dephased source": []}.get(key["setting"], [key["source"]])
        for lab in labs:
            reading = study.read_pair(lab["joint_tag_counts"], weights, data["comparisons"])
            assert reading == lab["reader"] and reading["matched_modes"] == expected
            if expected:
                assert reading["fidelity_intervals"][expected[0]][0] > .98
            else:
                for mode in ("g4", "g5"):
                    lo, hi = reading["fidelity_intervals"][mode]
                    assert lo < .5 < hi


def test_face_charge_and_antisymmetry_are_read_from_the_same_tagged_banks(record):
    data = record["colour_and_nucleon_readings"]["three_triplet_faces"]
    assert {row["id"] for row in record["composite_candidates"]} == {"neutron", "proton"}
    for lot, labs in data["archives"].items():
        key = data["source_key"][lot]
        for lab in labs:
            read = study.face_reading(lab["local_tag_triples_by_basis"], lab["joint_sector_word"],
                                      lab["source_off_reference_count_by_word"], data["comparisons"])
            assert read == lab["reader"]
            assert read["signed_material_reading"] == key["sector_source"].count("1") - 1
            assert study.relative_sector_count(lab["joint_sector_word"], lab["two_mark_reference_count_by_word"]) == (
                lab["reading_with_two_mark_reference"]) == read["signed_material_reading"] - 1
            assert read["certified_tripartite_entanglement"] == (key["internal_source_or_control"] == "determinant")
            if read["certified_tripartite_entanglement"]:
                assert np.sum(read["equal_pair_counts_by_basis"]) == 0 and read["determinant_fidelity_lower"] > .94
    for query, key in (("antineutron", "neutron"), ("n", "neutron"), ("pbar", "proton")):
        assert lookup(record, query)["id"] == key
    assert lookup(record, "antiproton")["channel_SM_charge_in_e"] == "−1"
    assert lookup(record, "antiproton")["selected_material_reading"]["relative_material_charge"] == -1
    assert lookup(record, "antiproton")["measured_material_charge"] == -1
    assert "two-mark reference" in lookup(record, "anti-up")["closest_tested_candidate"]
    assert "y to x" in lookup(record, "W-")["closest_tested_candidate"]
    assert lookup(record, "g8")["closest_tested_candidate"] == lookup(record, "gluon")["closest_tested_candidate"]
    assert len(record["species"]) == 17 and all(row["closest_tested_candidate"] for row in record["species"])


def test_internal_tag_transitions_follow_the_observed_clock_and_keep_both_circular_signs(record):
    shots = record["shots_per_particle_bank"]
    for lab in record["clocked_internal_doublet"]:
        assert sum(lab["published_bits_used"]) == 3 and lab["zero_contrast_x_to_y"]["yes"] == 0
        axes = np.array(lab["basis_x_y_axis"])
        np.testing.assert_allclose(axes @ axes.T, np.eye(3), atol=3e-12)
        for tick, r in enumerate(lab["accepted_tick_records"], 1):
            angle = tick * lab["angle_per_tick"]
            for name, chance in (("x_to_y", np.sin(angle)**2), ("y_to_x", np.sin(angle)**2),
                                 ("x_to_diagonal", np.cos(angle-np.pi/4)**2)):
                assert r[name]["born_probability"] == pytest.approx(chance)
                assert abs(r[name]["yes"]/shots-chance) < np.sqrt(np.log(2*36/.01)/(2*shots))
            assert r["axis_to_y"]["yes"] == r["minus_on_plus"]["yes"] == r["plus_on_plus"]["no"] == 0
