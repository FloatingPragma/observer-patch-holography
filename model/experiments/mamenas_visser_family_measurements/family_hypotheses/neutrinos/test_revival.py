import json

import numpy as np

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.neutrinos import (
    __main__ as study,
)


def test_archived_gates_and_order_on_full_six_dimensional_service():
    _, incident, _, g = study.apparatus()
    generators = study.law.generators(*study.law.port_vectors())
    assert len(incident) == 18 and sum(s < 0 for _, _, s in incident) == 9
    full = [
        study.law.seam_unitary(
            study.law.seam_terms(generators[a], generators[b]),
            np.sqrt(2) if sign < 0 else 0,
        )
        for _, (a, b), sign in incident
    ]
    for name, ops in (("F", full), ("B", full[::-1])):
        mat = np.eye(6)
        for u in ops:
            mat = u @ mat
        np.testing.assert_allclose(mat[:3, :3], g[name], atol=1e-14)
    z = study.tag_basis()
    F, B = g["F"], g["B"]
    assert np.max(abs(study.true_table(B @ F, z) - study.true_table(F @ B, z))) > 0.6
    f12 = np.linalg.matrix_power(F, 12)
    assert np.min(study.true_table(f12, z).diagonal()) > 0.999
    np.testing.assert_allclose(
        study.true_table(f12, z), study.true_table(f12, z.conj()), atol=1e-14
    )


def test_joint_return_operators_with_erasure():
    z = study.tag_basis()
    # An independent output frame; also allow an orthogonal refusal as level four.
    _, _, _, g = study.apparatus()
    U = g["B"] @ g["F"]

    def effect(frame):
        return sum(study.projector(np.kron(v.conj(), np.r_[U @ v, 0])) for v in frame.T)

    Z, X = effect(z), effect(z @ study.FOURIER)
    omega = sum(np.kron(v, np.r_[U @ v, 0]) for v in np.eye(3)) / np.sqrt(3)
    np.testing.assert_allclose(Z @ X, study.projector(omega), atol=2e-14)
    np.testing.assert_allclose(X @ Z, Z @ X, atol=2e-14)
    assert (
        np.min(np.linalg.eigvalsh(np.eye(12) + study.projector(omega) - Z - X)) > -1e-13
    )
    # The largest product-state overlap with the maximally entangled vector is 1/3.
    sv = np.linalg.svd(omega.reshape(3, 4), compute_uv=False)
    np.testing.assert_allclose(sv**2, 1 / 3, atol=1e-14)


def test_matched_native_and_exchange_first_receiver_on_joint_instrument():
    _, _, routes, g = study.apparatus()
    z = study.tag_basis()
    v = z[:, 1]
    source = study.marked(study.projector(g["F"] @ v))
    for arm, sector, swap in (
        ("native_opposite", 1, 0),
        ("native_uniform", 0, 0),
        ("exchange", 1, 1),
    ):
        host = study.law.SECTORS[sector] / 3
        joint = np.kron(source, host)
        out = study.law.exchange_control(routes[0][2], joint, swap)
        far = study.law.marginals(out)[1]
        cuts = study.flight(v, z, g["F"], routes, arm)
        np.testing.assert_allclose(cuts[0], far[:3, :3], atol=1e-14)
        if arm == "native_uniform":
            for row in cuts:
                np.testing.assert_allclose(row, np.eye(3) / 3, atol=1e-14)
        if arm == "native_opposite":
            for row in cuts:
                np.testing.assert_allclose(row, 0, atol=1e-14)


def test_held_predictions_classical_control_and_counted_daughters():
    data = json.loads((study.HERE / "results.json").read_text())
    assert data["scalar_bounds_count"] <= data["max_scalar_bounds"]
    for lab in data["labs"]:
        for panel in lab["banks"].values():
            local = panel["source_12_word_return"]
            for arm in local.values():
                assert study.compact(study.scores(arm["counts"])) == arm["scores"]
            assert local["native"]["scores"]["sum_point_lo_hi"][1] > 1.99
            assert local["classical_cycle"]["scores"]["F_Z"] == 1
            assert (
                local["classical_cycle"]["scores"]["sum_point_lo_hi"][1]
                < 4 / 3
                < local["classical_cycle"]["scores"]["sum_point_lo_hi"][2]
            )
            h = panel["held_population"]
            assert h["held"]["F12"]["markov_discrepancy_lower"] > 0.55
            assert h["FB_BF_difference_lower"] > 0.62
            flight = panel["flight"]
            for arm in flight.values():
                for cut in arm["cuts"]:
                    for counts in (
                        *cut["counts"]["Z"],
                        *cut["counts"]["X"],
                        *cut["fixed_tag_counts"],
                    ):
                        assert sum(counts) == study.N
                for arr in arm["fixed_frame_far_daughters"].values():
                    for row in arr:
                        assert sum(row) == study.N and sum(row[3:6]) == 0
            for cut in flight["exchange"]["cuts"]:
                assert cut["scores"]["sum_point_lo_hi"][1] > 1.99
            assert all(
                c[-1] == study.N
                for c in flight["native_opposite"]["fixed_frame_far_daughters"]["pulse"]
            )
            assert flight["native_uniform"]["far_signed_daughter_source_spread"][1] == 0
            assert flight["exchange"]["far_signed_daughter_source_spread"][1] > 0.1
            for row in flight["exchange"]["fixed_frame_far_daughters"]["uncoupled"]:
                assert row[6] == study.N
            three = flight["exchange_cycle"]["cuts"][2]["scores"]
            assert three["F_Z"] > 0.999 and three["F_X"] < 0.34


def test_atlas_schema():
    row = json.loads((study.HERE / "atlas.json").read_text())
    assert set(row) == {
        "family",
        "targets",
        "question",
        "alternatives",
        "readout",
        "result",
        "implication",
        "scope",
        "remaining",
    }
    assert row["targets"] == ["nu-e", "nu-mu", "nu-tau"]
    assert all(isinstance(x, str) and x for x in row["alternatives"])
    assert all(
        isinstance(row[k], str) and row[k]
        for k in set(row) - {"targets", "alternatives"}
    )
