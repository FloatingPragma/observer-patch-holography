import hashlib
import json

import numpy as np
from scipy.spatial.transform import Rotation

from . import __main__ as assay


def data():
    return json.loads((assay.HERE / "results.json").read_bytes())


def test_trace_prediction_and_dephased_control_on_unseen_rotations():
    rng = np.random.default_rng(6041)
    for a, b in Rotation.random(40, random_state=rng).as_matrix().reshape(20, 2, 3, 3):
        gate = np.kron(a, b)
        for source, mixed in ((assay.P0, False), (assay.DEPH, True)):
            actual = np.trace(assay.P0 @ gate @ source @ gate.T)
            assert abs(assay.model_return(a, b, mixed) - actual) < 2e-14
        assert abs(assay.model_return(a, a) - 1) < 1e-14
        assert abs(assay.model_return(a, a, True) - 1 / 3) < 1e-14
        crossed = assay.SWAP @ gate @ assay.SWAP @ gate
        np.testing.assert_allclose(crossed, np.kron(b @ a, a @ b), atol=1e-14)


def test_real_archive_cost_clocks_and_independent_constituents():
    d = data()
    assert d["level"] == 13 and d["cell"] == 0 and d["visits_per_word"] == 84
    assert d["positive_services_per_port"] == {"4": 2, "10": 2}
    assert d["word_budget_per_port"] == {"4": 4, "10": 4}
    assert (
        d["protocol_sha256"]
        == hashlib.sha256((assay.HERE / "PROTOCOL.md").read_bytes()).hexdigest()
    )
    raw = json.loads(assay.sphere.EXCERPT.read_bytes())
    tape = assay.sphere.steps(raw)
    ops, _, _ = assay.turns(
        tape, [2.0 if s < 0 else 0.0 for _, _, _, s in tape], d["sectors"]
    )
    for lab in d["labs"]:
        for n, stop in lab["opportunities"].items():
            bits = lab["full_clock_bits"]
            assert sum(bits[:stop]) == int(n) and bits[stop - 1]
        for n, rec in lab["scalar_echo"].items():
            for p in assay.PORTS:
                expected = np.linalg.matrix_power(ops[p], int(n))
                q = rec["constituents"][str(p)]
                angle = Rotation.from_matrix(expected).magnitude()
                assert q["angle_interval"][0] <= angle <= q["angle_interval"][1]
                assert (
                    np.linalg.norm(q["fitted_rotation"] - expected)
                    < d["one_matrix_error_bound"]
                )
            assert all(v["agrees"] for v in rec["held"].values())
            for k in ("matched4", "matched10"):
                assert rec["held"][k]["scalar"]["yes"] == d["shots"]
    a, b = d["labs"]
    assert (
        a["scalar_echo"]["7"]["constituents"] != b["scalar_echo"]["7"]["constituents"]
    )


def test_crossed_and_straight_orders_at_equal_cost_and_positive_phase_detector():
    d = data()
    for lab in d["labs"]:
        q = lab["scalar_echo"]["7"]["held"]
        assert (
            0.418
            < q["crossed_two_blocks"]["scalar"]["interval"][0]
            < q["crossed_two_blocks"]["scalar"]["interval"][1]
            < 0.421
        )
        assert (
            0.089
            < q["straight_two_blocks"]["scalar"]["interval"][0]
            < q["straight_two_blocks"]["scalar"]["interval"][1]
            < 0.0901
        )
        for p, v in lab["relative_singlet_phase"].items():
            for name, target in (("native", 0), ("singlet_phase", 0.17)):
                row = v[name]
                assert all(row["held_agrees"])
                assert row["interval"][0] < target < row["interval"][1]
                assert row["interval"][1] - row["interval"][0] < 0.000059
                assert (
                    row["reference_survival_32"]["yes"]
                    == row["trace_survival_32"]["yes"]
                    == d["shots"]
                )
            assert all(
                r["phase_radius"] is None for r in v["dephased"]["records"].values()
            )
    ivals = [
        v["native"]["interval"]
        for lab in d["labs"]
        for v in lab["relative_singlet_phase"].values()
    ]
    assert (
        -0.000029 < max(v[0] for v in ivals) < 0 < min(v[1] for v in ivals) < 0.000020
    )


def test_live_marginals_same_for_both_sources_after_every_pair_rotation():
    d = data()
    for j, lab in enumerate(d["labs"]):
        live = lab["live_word"]
        assert len(live["plus_AA_BB_AB"]) == 84
        assert all(0 <= s <= 2 for s in live["settings"])
        assert live["maximum_isotropic_marginal_drift"] < 1e-12
        assert live["trace"]["agrees"] and live["dephased_trace"]["agrees"]
        assert (
            live["trace"]["scalar"]["interval"][0] > 0.948
            and live["dephased_trace"]["scalar"]["interval"][1] < 0.32
        )
        for hits, s in zip(live["plus_AA_BB_AB"], live["settings"]):
            assert s == np.clip(
                2 * (hits[0] + hits[1] - 2 * hits[2]) / d["live_booking_shots"], 0, 2
            )
    assert (
        d["labs"][0]["live_word"]["settings"] != d["labs"][1]["live_word"]["settings"]
    )
    rng = np.random.default_rng(52991)
    for a, b in Rotation.random(8, random_state=rng).as_matrix().reshape(4, 2, 3, 3):
        gate = np.kron(a, b)
        for rho in (assay.P0, assay.DEPH):
            output = (gate @ rho @ gate.T).reshape(3, 3, 3, 3)
            for i in (0, 1):
                np.testing.assert_allclose(
                    np.trace(output, axis1=i, axis2=i + 2), np.eye(3) / 3, atol=1e-14
                )


def test_replay_and_atlas_interface():
    d = data()
    assert d["counted_banks"] == 1038 < d["elementary_limit"]
    a = json.loads((assay.HERE / "atlas.json").read_bytes())
    assert a == assay.atlas(d)
    assert a["targets"] == ["H"] and len(a["alternatives"]) == 3
    assert all(
        isinstance(a[k], str)
        for k in (
            "family",
            "question",
            "readout",
            "result",
            "implication",
            "scope",
            "remaining",
        )
    )
