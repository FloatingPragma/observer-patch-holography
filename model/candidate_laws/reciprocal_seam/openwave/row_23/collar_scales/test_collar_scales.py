"""Tests of the row 23 collar-scale record: receipt, fixed pre-registration, reader, criteria and controls."""

from fractions import Fraction as F
from itertools import permutations
import json
import math

import pytest

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_23.collar_scales import collar_scales as cs


@pytest.fixture(scope="module")
def result():
    return cs.report()


@pytest.fixture(scope="module")
def ctx():
    return cs.context()


def stats(node):
    """Every {value, standard_error, ratio, resolved} record below a node of the receipt."""
    if isinstance(node, dict):
        if set(node) == {"value", "standard_error", "ratio", "resolved"}:
            yield node
        else:
            for child in node.values():
                yield from stats(child)


def test_the_receipt_is_reproduced(result):
    assert matches(cs.OUT, result)


def test_the_preregistration_text_is_fixed():
    assert cs.sha(cs.PREREG.read_bytes()) == cs.PREREG_SHA256
    text = json.loads(cs.PREREG.read_text())
    assert "3.5 jackknife standard errors" in text["reader"]["resolution"]
    assert text["object"]["run_manifest_sha256"] == cs.DIGESTS["run_manifest_sha256"]
    assert text["object"]["run_file_sha256"] == cs.DIGESTS["run_file_sha256"]
    assert (cs.SHOTS, cs.THRESHOLD, cs.SIZES) == (64, 3.5, {"A": 2, "B": 7, "C": 19})


def test_the_collars_come_from_enrollment_alone(ctx):
    sphere, _, dist, fam, _ = ctx
    assert {x: len(fam[x]) for x in "ABC"} == {"A": 411, "B": 317, "C": 317}
    assert sorted(owners for _, owners in fam["A"]) == sorted(tuple(sorted(e)) for e in sphere.edges)
    for name in "BC":
        for centre, owners in fam[name]:
            assert len(owners) == cs.SIZES[name] and centre in owners
            reach = max(dist[centre][p] for p in owners)
            outside = [p for p in dist[centre] if p not in owners]
            assert all(dist[centre][p] >= reach for p in outside)
            assert all(p > max(q for q in owners if dist[centre][q] == reach)
                       for p in outside if dist[centre][p] == reach)


def test_the_reader_returns_the_two_stock_gibbs_parameter():
    assert math.isclose(cs.t_of(3, 2), 0, abs_tol=1e-12)
    for t in (-0.4, -0.1, 0.05, cs.T_PLANT, 0.9):
        antisymmetric = 3 * math.exp(-t * 4 / 3) / (3 * math.exp(-t * 4 / 3) + 6 * math.exp(-t * 10 / 3))
        assert math.isclose(cs.t_of(1, 2 * antisymmetric), t, abs_tol=1e-12)
    assert math.isclose(cs.t_of(6, 5), cs.T_PLANT, abs_tol=1e-12)
    assert math.isclose(cs.t_expected(10, 10), cs.T_PLANT, abs_tol=1e-12)
    assert math.isclose(cs.t_expected(10, 0), 0, abs_tol=1e-12)


def test_the_forecasts_precede_the_held_out_reading():
    with pytest.raises(ValueError, match="forecasts must be written first"):
        cs.read_held_out({}, {}, None)


def test_the_outcome_follows_the_preregistered_criteria(result):
    for record in stats(result):
        assert record["resolved"] == (abs(record["ratio"]) > 3.5)
    native, verdict = result["native"], result["criteria"]
    constant = (not any(native[x]["t"]["resolved"] for x in "ABC")
                and not any(d["resolved"] for d in native["differences_of_g2"].values()))
    assert verdict["N"] == constant
    assert verdict["R1"] == (native["A"]["t"]["resolved"] and native["B"]["t"]["resolved"])
    assert verdict["R2"] == native["differences_of_g2"]["A-B"]["resolved"]
    assert verdict["R4"] == any(native["separation"][str(d)]["t"]["resolved"] for d in range(2, 9))
    held = native["C"]
    assert verdict["R3"] == (native["forecasts_for_C"]["F_run_defined"] and not held["g2_minus_F_run"]["resolved"]
                             and held["g2_minus_F_const"]["resolved"])
    for_row = all(verdict[k] for k in ("R1", "R2", "R3", "R4", "R5"))
    assert result["outcome"].startswith("for the row" if for_row else "N:" if verdict["N"] else "mixed")
    assert native["separation"]["1"]["unlike_fraction"] == native["A"]["unlike_fraction"]


def test_the_gauss_control_holds_and_its_weakened_reader_fails(result):
    controls = result["controls"]
    for name in "ABC":
        row = controls["K1_gauss"][name]
        assert row["cuts_equal_to_enclosed_charge"] == row["collars"] and row["electric_coupling"] == "1"
        assert row["weakened_reader_collars_that_differ"] > 0
    assert controls["K1_passes"] and controls["K1w_passes"]


def test_the_static_potential_reads_the_boundary_length(result):
    rows = result["controls"]["K1b_static_potential"]
    assert all(rows[x]["boundary_sum_is_one_within_1e-9"] for x in "ABC")
    assert F(rows["A"]["mean_boundary_seams"]) < F(rows["B"]["mean_boundary_seams"]) < F(rows["C"]["mean_boundary_seams"])


def test_the_planted_coupling_is_resolved(result):
    k2 = result["controls"]["K2_planted_contact_coupling"]
    assert k2["pass"] == {"i": True, "ii": True, "iii": True, "iv": True, "v": True} and k2["passes"]
    assert abs(k2["A"]["t"]["ratio"]) > 3.5 and abs(k2["differences"]["A-B"]["ratio"]) > 3.5


def test_the_plant_changes_one_level_per_matched_seam(ctx):
    sphere, _, _, _, labels = ctx
    for shot in (0, 1, 63):
        new, matched = cs.plant(sphere, shot, labels[shot])
        assert set(new) == set(labels[shot])
        ends = [v for pair in matched for v in pair]
        assert len(ends) == len(set(ends))
        changed = {v for v in new if new[v] != labels[shot][v]}
        assert changed <= {b for _, b in matched}
        free = [(a, b) for a, _, b, _, _ in sphere.seams if a in new and b in new and (a, b) not in matched]
        assert all(a in ends or b in ends for a, b in free)
    draws = [cs.plant_draw(shot, a, a + 1) for shot in range(64) for a in range(200)]
    assert set(draws) == set(range(12))


def test_the_colour_names_change_no_count(ctx):
    sphere, _, _, fam, labels = ctx
    weights = {x: cs.pair_weights(fam[x]) for x in "ABC"}
    for shot in (0, 7, 63):
        base = {x: cs.count(weights[x], labels[shot]) for x in "ABC"}
        for image in permutations((1, 2, 3)):
            renamed = {v: image[c - 1] for v, c in labels[shot].items()}
            assert {x: cs.count(weights[x], renamed) for x in "ABC"} == base


def test_an_independent_recount_of_the_contact_pairs(ctx, result):
    """Shot by shot from the raw rows and the kernel draw, without Sphere.labels or the pair weights."""
    sphere = ctx[0]
    pairs = unlike = 0
    for shot in range(cs.SHOTS):
        level = {}
        for v in range(sphere.n):
            if sphere.rows[v, 0] == 1:
                trial = 0
                while True:
                    byte = cs.hashlib.sha256(b"reciprocal-seam-electric-stock\0"
                                             + cs.struct.pack("<4Q", cs.SEED, shot, v, trial)).digest()[0]
                    if byte < 255:
                        break
                    trial += 1
                if byte % 5 < 3:
                    level[v] = byte % 5
        for a in range(sphere.n):
            for s in range(3):
                b = int(sphere.g[a, s])
                if a < b < sphere.n and int(sphere.rows[a, 4 + s]) >> 4 != 3 and a in level and b in level:
                    pairs += 1
                    unlike += level[a] != level[b]
    assert (pairs, unlike) == (result["native"]["A"]["pairs"], result["native"]["A"]["unlike_pairs"])
