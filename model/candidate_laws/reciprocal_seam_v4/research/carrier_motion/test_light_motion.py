"""Controls on the active comparisons, blind inference and withheld queries."""

import json
from copy import deepcopy
from fractions import Fraction
from math import pi

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from . import light_check, light_motion, light_plan, light_score, light_table
from .registration import HERE


def read(key):
    return json.loads((HERE / (key + ".json")).read_bytes())


def test_predictions_and_separate_forward_sum():
    for step in (light_plan, light_score, light_motion, light_check):
        assert step.make() == read(step.__name__.split(".")[-1])
    checked = read("light_check")
    assert checked["forward"]["integration_error"] < 3e-9
    assert max(checked["forward"]["max_bin_error"].values()) < 2e-9
    for r in checked["opened"].values():
        assert r["distance_checks"] == 80
        assert r["probability_error"] < 1.6e-8
        assert r["electric_error"] < 0.00024
        assert r["raw_distance_error"] < 0.000082


def test_isolation_and_two_arrivals():
    cfg = read("phase_chart")["support"]
    names = read("compass_source")["names"]
    ab = read("light_capture")["source"]

    def run(seam):
        return light_check.advance(cfg, names, seam)

    front = run(ab)
    assert all(not any(row.values()) for row in front[:3])
    assert front[3]["WZ"] == Fraction(1, 729)
    assert front[3]["XT"] == Fraction(7, 2916)
    assert run(ab[::-1]) == [{k: -v for k, v in row.items()} for row in front]
    assert run((names["P"], names["V"]))[0]["PV"] == 3


def test_signs_and_blank_control():
    for eye in read("light_score")["meters"].values():
        assert eye["lower"] > 0.9394
        assert eye["worst"] < 0.000582
        for home in "PW":
            for sweep, sign in (("normal", 1), ("reverse", -1)):
                values = eye["scans"][home + "_" + sweep]
                for entry in values:
                    assert min(sign * entry[k]["electric_sin"] for k in "WT") > 0.939
                    assert sign * entry["flipped"]["electric_sin"] < -0.939
                center = values[2]["X"]
                assert abs(center["electric_sin"]) < center["radius_sin"]
    held = read("light_blind")["held"]
    blank = [[r[0][:], r[0][:]] for r in held]
    for row in blank:
        for j in (0, 1):
            row[j][1] += 2**57 - sum(row[j])
    with pytest.raises(ValueError, match="reference"):
        light_score.gain(blank, 0)


def test_noncommuting_marks_and_uniform_error():
    def rot(x):
        return Rotation.from_rotvec(x).as_matrix()

    rng = np.random.default_rng(73)
    for _ in range(12):
        n, *arms = Rotation.random(4, random_state=rng).as_matrix()[:, :, 0]
        k = rng.uniform(0.8, 3.1)
        half = rot(pi * n)
        ideal = np.exp(1j * k * np.dot(n, sum(arms)))
        for count in (1, 8, 64):
            op = np.eye(3)
            for a in arms:
                step = k * a / (4 * count)
                u = rot(step)
                op = (
                    np.linalg.matrix_power(u @ half @ rot(2 * step) @ half.T @ u, count)
                    @ op
                )
            signs = [np.trace(rot(t * n) @ op) / 3 for t in (0, pi / 2, -pi / 2)]
            assert abs(
                complex(*light_motion.linear(signs)) - ideal
            ) <= light_score.product_error(k, count, 3)
    assert light_score.product_error(3.1, 64, 3) < 0.0077


def test_anonymous_results_survive_renaming():
    raw = read("light_blind")
    labs = raw["labs"]
    reordering = [2, 6, 4, 3, 1, 0, 8, 7, 5]
    for bank in labs["P"]["scans"]:
        bank["booked"] = [bank["booked"][j] for j in reordering]
    q = light_motion.blind(raw["held"], labs)
    prior = read("light_motion")["agreement"]
    assert q["agreement"]["matching"] == [prior["matching"][i] for i in reordering]
    for t in q["surveys"].values():
        assert t["map"]["star_deficit"] < 0.123
        assert t["history"]["probability_radius"] < 1.12e-6
        assert t["history"]["inverse_defect"] < 5e-6
        assert t["history"]["reserved_field_error"] < 0.000164
        assert t["history"]["reserved_probability_error"] < 1.06e-8


def test_remove_times_or_reuse_a_single_direction():
    a, b = read("light_motion")["surveys"].values()
    match = light_motion.agree(a, b)
    assert match["placements"] == 2 and match["rival_mismatch"] > 0.25
    assert match["position_error"] < 0.000126
    assert match["step_error"] < 0.000179
    assert match["mean_step_error"] < 0.000044
    for q in a, b:
        q["history"]["probability"] = [[1 / 9] * 9]
    with pytest.raises(ValueError, match="unique"):
        light_motion.agree(a, b)
    raw = read("light_blind")
    repeat = deepcopy(raw["labs"]["P"])
    repeat["scans"] = [repeat["scans"][0]] * 6
    with pytest.raises(ValueError, match="filters"):
        light_motion.history(repeat, light_score.gain(raw["held"], 0), 0)


def test_disjoint_crossing_control():
    p = read("light_motion")["surveys"]["P"]
    lab = read("light_blind")["opened"]["P"]
    m = p["map"]
    assert all(
        abs(m["raw_squares"][lab.index(q)][lab.index("Y")] - 1) < 0.001 for q in "WT"
    )
    final = p["motion"]["intervals"][-1]["crossings"]
    assert [(lab[t["from"]], lab[t["to"]]) for t in final] == [("W", "Y")]
    change = deepcopy(p["history"])
    change["probability"][-1][lab.index("T")] -= 0.01
    change["probability"][-1][lab.index("W")] += 0.01
    with pytest.raises(ValueError, match="disjoint"):
        light_motion.recover(m, change)


def test_optional_isometry_and_isolated_clocks():
    checked = read("light_check")
    assert checked["common"]["frame"] == [[-1, 0, 0], [0, 0, -1], [0, -1, 0]]
    assert checked["common"]["gram_gap"] < 4.1e-8
    assert all(
        t["common_square_error"] < 0.00000343 for t in checked["opened"].values()
    )
    assert [q["darts"] for q in checked["isolated_clocks"].values()] == [96, 24]
    motion = read("light_motion")
    words = motion["surveys"]["W"]["map"]["words"]
    words[0][0] += 1
    with pytest.raises(AssertionError):
        light_check.exact_overlap(motion)


def test_simultaneous_position_and_both_electric_bits():

    q = light_table.make()
    assert q == read("light_table")
    assert q["agreement"] < 2.60e-8
    for t, m in q["surveys"].items():
        assert len(m["scans"]) == 4 and 5 not in m["scans"]
        assert m["min_terminal"] > m["radius"]
        assert 72 * m["radius"] < 0.00024
        assert m["rank_defect_bound"] < 0.000015
        assert m["omitted_error"] < 1.51e-8
        checks = q["direct"][t]
        assert checks["entries"] == 864 and checks["all"] < 2.88e-8
        for k in ("recovered", "queried"):
            assert checks[k]["WZ"]["lower"] > 0.0861
            assert checks[k]["XT"]["lower"] > 0.06825


def test_joint_reader_rejects_independent_position_and_field():

    table = np.asarray(read("light_table")["surveys"]["P"]["joint"])[-1]
    mass = table.sum(axis=(2, 3))
    shared = table.sum(axis=0)
    product = mass[:, :, None, None] * shared[None, :, :, :]
    assert abs(product.sum(axis=0) - shared).max() < 1e-7
    assert abs(product.sum(axis=(2, 3)) - mass).max() < 1e-7
    obs = light_table.contrast(product, read("light_blind")["opened"]["P"], 0)
    assert max(abs(v["difference"]) for v in obs.values()) < 1e-13


def test_three_directions_leave_a_positive_pair_unresolved():

    for lab in read("light_blind")["labs"].values():
        a = np.array(light_table.filters(lab), float)
        _, _, v = np.linalg.svd(a[:7])
        x = np.full(9, 1 / 9)
        y = x + 0.1 * v[-1]
        z = x - 0.1 * v[-1]
        assert min(y) > 0 and min(z) > 0
        assert max(abs(a[:7] @ (y - z))) < 1e-12
        assert max(abs(a @ (y - z))) > 0.01
        with pytest.raises(ValueError, match="independent"):
            light_table.select([list(a[0])] * 13)
