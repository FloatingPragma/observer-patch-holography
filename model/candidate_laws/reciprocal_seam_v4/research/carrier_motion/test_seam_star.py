"""A separate oscillator, the lost normal and tests of the local comparison."""

from copy import deepcopy

import numpy as np
import pytest

from . import seam_star as s
from . import seam_star_check as check
from .test_motion import same, saved

RAW = saved("seam_star_signs")
RULER = saved("seam_ruler_signs")
READ = saved("seam_star")


def test_two_independent_inversions():
    same(s.make(), READ)
    star = saved("seam_star_source")
    visits = [str(i[0]) for i in star["visits"]]
    assert [i[2] for i in star["visits"]] == [24, 38, 39]
    assert all(i[2] == i[3] for i in star["visits"])
    for panel, team in zip(RAW["panels"], READ["teams"], strict=True):
        # Without the key, the other panel, the terminal counts or the
        # numerical value of a single area. Shuffling both series is harmless.
        trial = deepcopy(panel)
        trial["cuts"].reverse()
        trial["pilot"].reverse()
        initial = s.identify(trial, RULER["survey"])
        assert [i["arm"] for i in initial["cuts"]] == [*visits, visits[0]]
        assert initial["six_times_volume_lower"] > 0.00733
        assert initial["eigenvalue_lower"] > 0.105
        assert initial["cuts"][-1]["rate"][1] < -22
        assert team["held"]["max_error"] < 2.6e-7
        assert team["control_held"]["max_error"] < 1.58e-7
        assert 0.0011 < team["change"][0] < team["change"][1] < 0.00118
    assert READ["consensus"]["velocity_gap"] < 2.43e-5
    assert READ["consensus"]["position_gap"] < 2.74e-7


def test_forward_oscillators_and_return():
    raw = check.make()
    same(raw, saved("seam_star_check"))
    assert raw["field_bins"] == 100
    assert raw["mean_truncation_bound"] < 4.2e-9
    assert raw["largest_abs_mean_error"] < 3.38e-8
    assert raw["terminal_bin_error"] < 5e-8
    for team in READ["teams"]:
        for p, z in zip(raw["terminal"][1:], team["cuts"], strict=True):
            assert np.max(abs(np.array(p) - z["predicted"]) - z["radii"]) <= 0
        q = raw["dephased_last"]
        assert abs(q[2] - raw["terminal"][-1][2]) > 0.00113
        assert abs(q[2] - team["marked"]["predicted"][2]) < team["marked"]["radii"][2]
        with pytest.raises(ValueError, match="Reserved occupation"):
            s.score(team, [*RAW["reserve"][:3], RAW["reserve_marked"]])


def test_exact_parked_kernels():
    # Independent contraction restricted to the two rings the pilots can see.
    star = saved("seam_star_source")
    C, A, index = check.physical(star)
    S = (C.multiply(1 / (9 * A)) @ C.T).toarray()
    incidence = C.astype(np.int64)

    # Intermediate exterior columns can carry half, third and quarter weights.
    def scaled_s(v):
        f = 12 * (incidence.T @ v)
        assert not np.any(f % A[:, None])
        return incidence @ (f // A[:, None])

    for panel in RAW["panels"]:
        labs, F, P, *_ = s.calibrate(panel)
        U = np.eye(len(S))[:, [index[str(star["hub"]), b][0] for b in labs]]
        eye = np.array(
            [
                np.eye(len(S))[index[panel["home"], b][0]] * index[panel["home"], b][1]
                for b in panel["ports"]
            ]
        )
        # Exact contraction on the registered integers, independent of the
        # pilot fit and the dense floating calculation which follows.
        ints = U.astype(np.int64)
        read = eye.astype(np.int64)

        first = scaled_s(ints)
        second = scaled_s(first)
        h9_times_12 = read @ first
        g81_times_144 = read @ (216 * first - second)
        exact = (
            [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]]
            if len(read) == 3
            else [[-1, 0, 1], [0, -1, 1]]
        )
        assert np.array_equal(h9_times_12, 12 * np.array(exact))
        assert np.array_equal(g81_times_144, 12 * F.astype(int) @ h9_times_12)
        J = eye @ U
        H = eye @ S @ U
        G = eye @ (2 * S - S @ S) @ U
        assert max(abs(9 * G - F @ H).ravel()) < 1e-14
        assert np.max(abs(P - (9 * H + F @ J - 9 * J))) < 1e-14
        for row in panel["pilot"]:
            j = labs.index(row["leaf"])
            for pair, expected in zip(
                row["records"], [-J + H, -J + H + G], strict=True
            ):
                assert np.max(abs(s.contrast(pair) - expected[:, j])) < 2 * s.EPS
        for i in range(3):
            for q, t in [(0.34, 0.25), (-0.28, -0.04), (0.15, -0.2)]:
                current = -J[:, i] * q + H[:, i] * t
                after = (-J + H)[:, i] * q + G[:, i] * t
                k, a, b = s.sparse(P, 9 * after - F @ current, 1e-12)
                assert i == k and a <= q <= b


def test_missing_normal_and_extra_local_reading():
    hub, leaf = [np.array(x["P"]) for x in READ["teams"]]
    # Two distinct mixtures in the absence of the one-arm premise.
    u = np.array([0.2, 0, 0])
    v = u + 0.05
    assert np.allclose(leaf @ u, leaf @ v)
    assert np.linalg.matrix_rank(leaf) == 2
    assert np.linalg.matrix_rank(np.vstack((leaf, np.ones(3)))) == 3
    assert np.linalg.norm(hub @ (u - v)) > 0.17
    assert np.linalg.matrix_rank(hub) == 3
    with pytest.raises(ValueError, match="Unresolved transfer"):
        s.sparse(leaf, np.zeros(2), 1e-6)


def test_failed_clock_and_pilot():
    first = deepcopy(RAW["panels"][1])
    p = first["cuts"][0]
    p["clock"][0] = p["clock"][1]
    with pytest.raises(ValueError, match="Clock"):
        s.identify(first, RULER["survey"])
    bad = deepcopy(RAW["panels"][0])
    bad["pilot"][0]["records"][1].reverse()
    with pytest.raises(ValueError, match="Pilot"):
        s.identify(bad, RULER["survey"])


def test_spatial_transform_and_exclusion():
    a, b = READ["teams"]
    R = np.array(READ["consensus"]["right_to_left"])
    assert np.array_equal(R.T @ R, np.eye(3))
    assert np.allclose(b["origin"] @ R + READ["consensus"]["translation"], a["origin"])
    for team in [a, b]:
        # The lower bound concerns four consecutive centres of one launch.
        x = np.array([team["origin"], *[z["local_centre"] for z in team["cuts"][:3]]])
        m = np.diff(x, axis=0)
        assert (
            np.sqrt(np.linalg.det(m @ team["gram"] @ m.T))
            > team["six_times_volume_lower"]
        )
        p = deepcopy(team)
        p["gram"][0][1] = 0.1
        with pytest.raises(ValueError, match="Metric"):
            s.compare(team, p)


def test_private_arm_selection():
    from scipy.special import roots_hermitenorm

    v, w = roots_hermitenorm(40)
    readings = []
    for incoming in [0, 1]:
        electric = incoming + np.sqrt(18) * v
        angle = np.hypot(np.pi / 4, (1 - 2 * electric) / 216)
        transfer = (np.pi * np.sin(angle) / 4 / angle) ** 2
        readings.append(w @ transfer / np.sqrt(2 * np.pi))
    assert abs(readings[0] - readings[1]) < 1e-13
    for report in READ["teams"]:
        mixed = report["mixed"]
        assert (
            max(abs(np.array(mixed["signed"]) - readings[0] / 3) - mixed["radius"]) <= 0
        )
        assert 0.09357 < report["mixed_height"][0] < report["mixed_height"][1] < 0.09392
        assert report["full_held"]["max_error"] < 7.72e-7
    leaf = READ["teams"][1]
    pair = leaf["mixed"]["first_pair"][:2]
    assert max(map(abs, pair)) < leaf["component_error"]
    with pytest.raises(ValueError, match="Unresolved"):
        s.sparse(np.array(leaf["P"]), pair, leaf["component_error"])
    trial = deepcopy(RAW["unlabelled"][1])
    trial["extra"][1] = trial["extra"][0]
    wrong = s.unrestricted(RAW["panels"][1], [trial])[0]
    with pytest.raises(ValueError, match="Reserved"):
        s.score(
            {"locations": leaf["locations"], "cuts": [wrong]},
            [RAW["reserve_unlabelled"]],
        )


def test_one_stop_needs_no_later_or_arm_data():
    from . import seam_star_one as one

    doc = deepcopy(RAW)
    for panel in doc["panels"]:
        for row in panel["pilot"]:
            row["records"] = row["records"][:1]
        panel["cuts"].reverse()
    for row in [
        *doc["unlabelled"],
        *doc["mark_then_return"],
        *(r for p in doc["panels"] for r in p["cuts"]),
    ]:
        row["clock"] = row["clock"][:1]
        row.pop("next")
        row.pop("extra", None)

    b, rad, moves, det, mixed, changed = one.read(
        doc["panels"], doc["unlabelled"], doc["mark_then_return"]
    )
    report = one.make()
    same(report, saved("seam_star_one"))
    assert b.tolist() == [[-2, 1], [1, -2], [1, 1]]
    assert max(rad) < 2.46e-6 and det[1] < -0.015626
    assert min(report["six_times_volume_lower"]) > 0.00733
    assert report["held"]["max_error"] < 1.63e-7
    assert all(0.999967 < a < b < 1.000033 for a, b in report["length_ratios_to_first"])
    check_rows = saved("seam_star_check")
    terminal = np.array(check_rows["terminal"])[:, 1:]
    for actual, q in zip(np.diff(terminal, axis=0), moves, strict=True):
        assert max(abs(actual - np.array(q, float)) - np.array(rad, float)) < 0
    assert max(abs(np.array(mixed, float) - terminal[1].sum() / 3)) < 1e-7
    assert (
        abs(float(changed[1]) - check_rows["dephased_last"][2] + terminal[3, 1]) < 1e-7
    )
    with pytest.raises(ValueError, match="plane"):
        one.determinant([moves[0], moves[1], moves[0]], rad)


def test_five_comparisons_are_necessary_for_the_linear_problem():
    # Unknowns are q_1,q_2,q_3 and the independent timing differences u,v.
    B = np.array([[-2, 1], [1, -2], [1, 1]])
    A = np.block([[-np.eye(3), B], [np.zeros((2, 3)), np.eye(2)]])
    target = np.column_stack((np.eye(3), np.zeros((3, 2))))
    assert np.array_equal(np.column_stack((-np.eye(3), B)) @ A, target)
    for i in range(5):
        # Dropping any one comparison permits distinct q on the same record.
        unit = np.eye(5)[i]
        null = np.r_[B @ unit[3:] - unit[:3], unit[3:]]
        assert np.array_equal(A @ null, unit) and (target @ null).any()

    from . import seam_star_one as one

    p, k = deepcopy(RAW["panels"])
    k["pilot"][0]["records"][0].reverse()
    with pytest.raises(ValueError, match="Inconsistent"):
        one.calibrate(p, k)
