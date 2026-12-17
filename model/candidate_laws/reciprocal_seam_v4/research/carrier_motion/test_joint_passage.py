"""Separate checks on the driven response and the signed moving comparison."""

import json
from copy import deepcopy
from itertools import pairwise, product
from math import cos, pi, sin, tan

import numpy as np
import pytest
from scipy.linalg import expm

from . import joint_audit as audit
from . import joint_plan as plan
from . import joint_score as score
from .registration import HERE


def read(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def test_apparatus_and_bins():
    for name, func in (
        ("joint_plan", plan.make),
        ("joint_audit", audit.make),
        ("joint_score", score.make),
    ):
        assert read(name) == func()
    checks = read("joint_audit")
    assert checks["integration_bound"] < 2.11e-9
    assert (
        len(checks["max_bin_errors"]) == 12
        and max(checks["max_bin_errors"].values()) < 4.83e-8
    )
    assert read("joint_turns")["passage"] == score.digest(score.RAW)


def test_dwell_time_from_two_level_matrix():
    # Compare the two simplex integrals to a direct exponential for a
    # family of electric detunings. Inspect the signed first moments.
    g = pi / 4
    stay = 0.5 - tan(g) / (2 * g)
    assert -0.137 < stay < -0.136
    for cross in (False, True):
        x, w = audit.simplex(cross)
        assert abs(w.sum() - (1j * sin(g) if cross else cos(g))) < 1e-13
        assert abs((w @ x) / w.sum() - (0.5 if cross else stay)) < 1e-13
        for eta in np.linspace(-0.15, 0.15, 13):
            exact = expm(-1j * np.array([[0, -g], [-g, eta]]))[int(cross), 0]
            assert abs(w @ np.exp(-1j * x * eta) - exact) < 1e-12


def test_two_distinct_clocks_and_hidden_release():
    sample, plan0, bench, score0 = map(
        read, ("joint_passage", "joint_plan", "joint_bench", "joint_score")
    )
    assert 15750 < score0["B_per_A"][0] < score0["B_per_A"][1] < 15870
    for home in "PW":
        meter = bench["homes"][home]
        p = plan0["homes"][home]
        r = score0["homes"][home]
        assert max(o["error"] for o in r["hidden"]) < 0.000334
        assert min(o["other_best"] for o in r["hidden"]) > 0.003
        assert min(o["controls"]["no_stay"] for o in r["hidden"]) > 0.013
        assert r["worst"] < 0.000815
        assert p["min_separation"] > 2 * plan.RADIUS
        assert r["check"]["compatible"] == ["344", "345"]
        assert all(
            p["proposed"]["344"][tag] == p["proposed"]["345"][tag]
            for tag in plan.RESERVE
        )
        # Neither register can substitute the reserve for the shorter paths.
        with pytest.raises(ValueError, match="unresolved"):
            score.identify(meter, p, sample["reserve"], home, None)
        false = deepcopy(sample["hidden"][0])
        false["active"] = meter["active"][0]
        false["idle"] = meter["passive"][1]
        with pytest.raises(ValueError, match="Outside"):
            score.identify(meter, p, false, home, None)
        if home == "W":
            # Fourth and eighth visits both nearly return to the initial
            # end. The active clock cannot separate them at this precision.
            false["active"] = meter["active"][3]
            with pytest.raises(ValueError, match="unresolved"):
                score.resolve(meter, false, home)


def test_quarter_turns_and_reflection():
    # Polarize arbitrary orientations, including near-coplanar ones.
    rng = np.random.default_rng(9051)
    for _ in range(24):
        vectors = rng.normal(size=(3, 3))
        vectors /= np.linalg.norm(vectors, axis=1)[:, None]
        g = np.zeros((3, 3))
        for i in range(3):
            for j in range(i + 1, 3):
                for a, b in product((-1, 1), repeat=2):
                    g[i, j] -= (
                        a * b * np.trace(turn(vectors[j], b) @ turn(vectors[i], a)) / 8
                    )
                assert abs(g[i, j] - vectors[i] @ vectors[j]) < 1e-13
        signed = 0
        for a, b, c in product((-1, 1), repeat=3):
            signed += (
                a
                * b
                * c
                * np.trace(
                    turn(vectors[2], c) @ turn(vectors[1], b) @ turn(vectors[0], a)
                )
                / 8
            )
        assert abs(signed - np.linalg.det(vectors)) < 1e-13


def turn(u, s):
    x, y, z = u
    return expm(s * pi / 2 * np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]]))


def test_motion_and_mutations():
    records = read("joint_score")
    assert max(records["max_position_residual"].values()) < 4.8e-7
    for k, data in records["homes"].items():
        for tag, v in data["motions"].items():
            gram = np.asarray(v["gram"])
            assert abs(v["volume"] ** 2 - np.linalg.det(gram)) < 2e-6
            assert v["survey_difference"] < 0.00000071
            assert v["max_field_discrepancy"] < 5.1e-8
            assert abs(v["change_in_frequency"]) > 3e-5
            if tag == "PT":
                assert (
                    min(
                        1
                        - sum(
                            abs(x) + 1.5 * v["mean_radius"] for x in np.delete(row, i)
                        )
                        for i, row in enumerate(gram)
                    )
                    > 0.105
                )
                assert np.sign(v["volume"]) == (-1 if k == "P" else 1)
                assert all(0.52568 < abs(x) < 0.52578 for x in v["height"])
            else:
                assert -0.000021 < v["height"][0] < 0 < v["height"][1] < 0.000021
            assert np.allclose(
                np.diff(v["positions"], axis=0),
                np.array(v["velocity_estimates"]) * np.mean(data["interval"]),
            )
            seq = read("joint_turns")["reports"][tag]
            ref = read("joint_passage")["reserve"]["fields"][tag]
            for entry in seq:
                entry["booked"] = {i: -s for i, s in entry["booked"].items()}
            opposite = score.geometry(seq, k, v["history"], ref)
            assert (
                np.array_equal(opposite["gram"], gram)
                and opposite["volume"] == -v["volume"]
            )
            for entry in seq:
                if list(entry["booked"]) == ["PV"]:
                    entry["counts"][k] = seq[0]["counts"][k]
            with pytest.raises(ValueError, match="Single turn"):
                score.geometry(seq, k, v["history"], ref)


def test_delivery_and_unsampled_squares():
    from . import joint_compare, joint_frame

    for module in (joint_frame, joint_compare):
        name = module.__name__.split(".")[-1]
        result = module.make()
        assert read(name) == result
    for values in result["measurements"].values():
        assert max(r["error"] for r in values.values()) < 1.41e-6
        assert all(values[k]["wrong_gap"] > 1.1044 for k in ("TW", "TZ"))
        assert all(values[k]["wrong_gap"] == 0 for k in ("XW", "XZ"))
    assert max(result["position_errors"].values()) < 5.7e-7


def test_one_exact_frame_fits_all_returns():
    # A common realization from three unit vectors. Test all fifteen
    # distances plus every single, paired and triple sign in both labs.
    earlier = read("echo_route")
    frame = read("joint_frame")
    audit0 = read("joint_compare")
    records = read("joint_turns")["reports"]
    last = read("joint_tie")["records"]
    for home, lab, orientation in (("P", "A", -1), ("W", "B", 1)):
        u = 1 / np.sqrt(5)
        s = np.sqrt(1 - u * u)
        y = (u + u * u) / s
        a = np.array([1.0, 0, 0])
        b = np.array([u, s, 0])
        c = np.array([-u, y, orientation * np.sqrt(1 - u * u - y * y)])
        points = {"P": a * 0, "V": a, "X": a + b, "T": a + b + c, "W": c, "Z": c - a}
        for station, bands in frame["homes"][home]["coordinates"].items():
            assert all(
                l <= x <= r for (l, r), x in zip(bands, points[station], strict=True)
            )
        pairs = set()
        for tag, route in (("PT", "PVXT"), ("VZ", "VPWZ")):
            sq = earlier["surveys"][lab]["routes"][route]["squares"]
            for i, p in enumerate(route):
                for j, q in enumerate(route[:i]):
                    diff = points[p] - points[q]
                    assert abs(sq[i][j] - diff @ diff) < earlier["squared_radius"]
                    pairs.add(frozenset(p + q))
        for (p, q), value in audit0["measurements"][home].items():
            diff = points[p] - points[q]
            assert abs(diff @ diff - value["measured"]) < audit0["survey_radius"]
            pairs.add(frozenset(p + q))
        assert len(pairs) == 15
        for seq, phys in [
            (records["PT"], {"PV": a, "VX": b, "XT": c}),
            (records["VZ"], {"PV": -a, "PW": c, "WZ": -a}),
            (last, {"PV": a, "VX": b, "PW": c}),
        ]:
            for trial in seq:
                arr = np.asarray(trial["counts"][home]) / plan.TALLY
                measured = arr[1::2].sum() - arr[2::2].sum()
                opts = trial.get("booked", trial.get("pulses"))
                rot = np.eye(3)
                for label, vec in phys.items():
                    if label in opts:
                        rot = turn(vec, opts[label]) @ rot
                assert abs(measured - (1 - arr[0]) * rot.trace() / 3) < 3 * plan.EPS
        for tag, h in (("PT", "PPVXTT"), ("VZ", "VVPWZZ")):
            for (x, y), band in zip(
                pairwise(h), frame["homes"][home]["velocities"][tag], strict=True
            ):
                unit = np.mean(read("joint_score")["homes"][home]["interval"])
                assert all(
                    lo <= v <= hi
                    for (lo, hi), v in zip(
                        band, (points[y] - points[x]) / unit, strict=True
                    )
                )
