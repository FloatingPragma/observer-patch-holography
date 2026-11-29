import json

import numpy as np

from . import __main__ as experiment
from .atlas import assemble


def receipt():
    return json.loads((experiment.HERE / "results.json").read_bytes())


def test_native_cell_rotations_and_irreducible_characters():
    x, y = experiment.mv.port_vectors()
    basis = [np.eye(3).ravel() / np.sqrt(3), *[experiment.gauge.pair_modes()[f"g{i}"] for i in (2,5,7)],
             *[experiment.gauge.pair_modes()[f"g{i}"] for i in (1,3,4,6,8)]]
    sectors = [sum(np.outer(b, b.conj()) for b in group) for group in (basis[:1], basis[1:4], basis[4:])]
    characters = []
    base = experiment.mv.seam_kraus((0, 1), .8)
    for g in experiment.rotations():
        r, r2 = [np.linalg.lstsq(v, v[list(g)], rcond=None)[0].T for v in (x, y)]
        image = experiment.mv.seam_kraus((g[0], g[1]), .8)
        for idx, m in enumerate((r, r2)):
            block = slice(3*idx, 3*idx + 3)
            np.testing.assert_allclose(m @ base[idx][block, block] @ m.T, image[idx][block, block], atol=2e-13)
        double = np.kron(r, r)
        for projection in sectors:
            np.testing.assert_allclose(projection @ double, double @ projection, atol=1e-13)
        characters.append([np.trace(p @ double) for p in sectors])
    characters = np.array(characters)
    np.testing.assert_allclose(characters.conj().T @ characters/len(characters), np.eye(3), atol=1e-13)
    for p in (0,1):
        ranks = [np.rint([q.trace().real for q in experiment.projectors(m)]).tolist()
                 for m in experiment.physical_rotation(p)[1:]]
        assert ranks == [[0,1,1,1,0], [1,0,1,0,1]]


def test_native_colour_template_splits_on_all_sixty_rotations():
    d = receipt()
    n = d["shots"]
    for lab in d["labs"]:
        angular = lab["full_rotation_filters"]["local_pair_icosahedral_1_3_5_counts"]
        for label, counts in angular.items():
            k = 0 if label == "trace" else 1 if label in ("g2","g5","g7") else 2
            assert len(counts) == 3 and sum(counts) == counts[k] == n
        high = lab["native_angular"]["0"]["counts"]
        assert high["photon_0"][1] / n > .75 and high["photon_1"][3] / n > .75
        assert .7 < (high["g1_0"][0]+high["g1_0"][4])/n < .75
        assert not high["g2_0"][0] and not high["g2_0"][4]


def test_actual_poles_helicity_both_directions_and_counterattachments():
    d = receipt()
    n, er = d["shots"], d["mean_error"]
    for lab in d["labs"]:
        for label, branch in lab["routed"].items():
            for k in (1,-1):
                q = branch["arrival"][str(k)]
                assert abs(q["site_hits"]/n-q["expected_site_probability"]) < d["probability_error"]
                assert k * q["winding_shift_eight_sites"]["mean"][1] > .38
                for m in (1,-1):
                    angular = branch["spatial"][f"k{k}_pol{m}"]
                    assert angular["counts"][experiment.WEIGHTS.index(k*m)] == n == sum(angular["counts"])
                    predicted = np.exp(-4j*np.pi*k*m/5)
                    assert abs(complex(*angular["held_double_rotation"]["mean"]) - predicted) < np.sqrt(2)*er
            assert branch["conditional_enrollments"]["1"]["rejected_starts"] > 100*n
        control = lab["alternative_polarimeter"]
        for key, m in (("vector",1), ("second_triplet",2), ("longitudinal",0)):
            assert control[key]["character_counts"][experiment.WEIGHTS.index(m)] == n
            assert abs(control[key]["same_field_site_hits"]/n -
                       lab["routed"]["Z"]["arrival"]["1"]["expected_site_probability"]) < d["probability_error"]


def test_same_field_charge_colour_and_wrong_dictionary():
    d = receipt()
    for lab in d["labs"]:
        for key, row in lab["routed"].items():
            expected_step = {"W+":1, "W-":-1}.get(key, 0)
            assert row["matter"]["resolved_charge_steps"] == [expected_step]
        routed = lab["routed"]
        assert routed["W+"]["matter"]["resolved_out_in"] == [[0,1]]
        assert routed["W-"]["matter"]["resolved_out_in"] == [[1,0]]
        assert routed["photon+"]["matter"]["resolved_out_in"] == [[1,1],[2,2]]
        assert routed["Z"]["matter"]["resolved_out_in"] == [[0,0],[1,1],[2,2]]
        assert abs(routed["photon+"]["matter"]["matrix"][0][0]["mean"][0]) < d["mean_error"]
        assert routed["Z"]["matter"]["matrix"][0][0]["mean"][0] > .23
        assert lab["alternative_matter"]["photon+"]["matrix"][0][0]["mean"][0] > .15
        assert lab["alternative_matter"]["no_vertex"]["resolved_out_in"] == []
        rank = lab["colour_current_rank"]
        assert rank["smallest_singular_lower"] > .34 and rank["bracket_1_4_norm_lower"] > .084
        assert rank["residual_bracket_minus_quarter_g7"] < rank["residual_allowance"]
        assert .255 < rank["absorption_spectral_band_max"] < .3
        for name in experiment.COLOURS:
            assert all(min(x) >= 3 for x in routed[name]["matter"]["resolved_out_in"])


def test_scalar_rotation_and_local_references_are_distinct():
    d = receipt()
    for lab, previous in zip(d["labs"], d["archived_native_scalar"]):
        assert .44 < previous["local_transitions"]["axial_circular"]["frequency"] < .46
        assert .89 < previous["local_transitions"]["opposite_circular"]["frequency"] < .91
        raw = lab["native_scalar"]
        for plate in ("rotated_0","rotated_1","colour_reference","charge_reference"):
            assert abs(raw[f"both_{plate}"]["phi"]-raw["baseline"]["phi"]) < 8 * d["probability_error"]
            assert abs(raw[f"one_{plate}"]["phi"]-raw["baseline"]["phi"]) > .08
        assert lab["full_rotation_filters"]["proper_cubic_rotations"] == 24
        assert lab["full_rotation_filters"]["scalar_cubic_trivial_other_counts"] == {
            "equal_coin": [d["shots"],0], "odd_control": [0,d["shots"]]}
        for k in (0,1):
            for name, index in (("scalar",0), ("circular_control",1)):
                angle = lab["protected_scalar_spatial"][f"k{k}_{name}"]
                assert sum(angle["counts_m_0_1_2_3"]) == angle["counts_m_0_1_2_3"][index] == d["shots"]


def test_readout_budget_and_atlas_cover_all_requested_targets():
    d = receipt()
    assert d["banks_or_category_bounds"] == 4888 < d["maximum_banks"]
    assert 0 < d["zero_hits_upper_probability"] < 4.27e-7
    a = json.loads((experiment.HERE/"atlas.json").read_bytes())
    assert a == assemble(d)
    assert set(a) == {"photon","gluon","W","Z","H"}
    for label, count in (("W",2),("gluon",8)):
        assert len({row["label"] for row in a[label]["components"]}) == count
        assert all(set(row) == {"label","spin","colour","charge","mass"} for row in a[label]["components"])
    assert all(all(row[k] for k in ("charge","colour","spin","mass","remaining")) for row in a.values())
