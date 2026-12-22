import json
from itertools import product

import numpy as np

from . import __main__ as g


def test_real_reference_cannot_distinguish_circular_conjugates():
    pair = g.gauge.tags()["photon"]
    np.testing.assert_allclose(pair[0].conj(), pair[1], atol=1e-13)
    real_host = np.diag([1.0, 0.0, 0.0])
    np.testing.assert_allclose(
        g.branches(pair[0], real_host), g.branches(pair[1], real_host), atol=1e-12
    )
    for pair in [g.gauge.tags()[k] for k in g.CHANNELS]:
        host = pair[0]
        expected = (
            0.375 * g.negative_swap(g.rotate(host, g.GATES[0]), host) * g.dark(host)[1]
        )
        raw = g.specimen_records(pair, host, "live", [0, 0])
        observed = raw[1][:, :, :, 1].sum() - raw[0][:, :, :, 1].sum()
        np.testing.assert_allclose(observed, expected, atol=2e-12)
        assert expected > 0.007
        stock = g.specimen_records(pair, host, "stock_only", [0, 0])
        payload = g.specimen_records(pair, host, "payload_only", [0, 0])
        for i in g.SIGNS:
            np.testing.assert_allclose(
                stock[i].sum(axis=2), raw[i].sum(axis=2), atol=1e-12
            )
            np.testing.assert_allclose(
                payload[i].sum(axis=2), payload[0].sum(axis=2), atol=1e-12
            )
            assert stock[i][:, :, 1, :].sum() < 1e-13
        np.testing.assert_allclose(
            payload[1][:, :, 1, :].sum() - payload[0][:, :, 1, :].sum(),
            0.75,
            atol=2e-12,
        )


def test_tensor_execution_full_reference_and_two_local_services():
    pair = g.gauge.tags()["photon"]
    v = np.column_stack([g.ray(p) for p in pair])
    omega = np.zeros((2, 3, 3, 3), complex)
    for x in range(2):
        omega[x] = np.einsum("a,b,c->abc", v[:, x], v[:, 0], v[:, 0]) / np.sqrt(2)
    for b, c, route in product(g.SIGNS, g.SIGNS, [False, True]):
        u = g.GATES[0] if b else g.I3
        w = g.GATES[1] if c else g.I3
        wave = np.einsum("ia,jb,rabc->rijc", u, u, omega)
        if route:
            wave = wave.swapaxes(1, 2)
        wave = np.einsum("jb,kc,rabc->rajk", w, w, wave)
        if route:
            wave = wave.swapaxes(2, 3)
        far = np.einsum("rabj,sabk->rjsk", wave, wave.conj()).reshape(6, 6)
        accepted = w @ u @ v
        ideal = np.r_[accepted[:, 0], accepted[:, 1]] / np.sqrt(2)
        if route:
            np.testing.assert_allclose(far, np.outer(ideal, ideal.conj()), atol=2e-12)
        else:
            np.testing.assert_allclose(
                far, np.kron(np.eye(2) / 2, g.rotate(pair[0], w)), atol=2e-12
            )


def test_equal_colour_marginals_survive_the_same_history():
    templates = g.pair_modes()
    rng = np.random.default_rng(487)
    for a, b in (("g1", "g3"), ("g1", "g2"), ("g4", "g5"), ("g6", "g7")):
        x, y = (np.outer(templates[t], templates[t].conj()) for t in (a, b))
        for _ in range(3):
            left, right = (
                np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]
                for _ in range(2)
            )
            x, y = (g.rotate(z, np.kron(left, right)) for z in (x, y))
            for m, n in zip(g.gauge.marginals(x), g.gauge.marginals(y), strict=True):
                np.testing.assert_allclose(m, n, atol=1e-12)
                np.testing.assert_allclose(
                    g.negative_swap(m, m), g.negative_swap(n, n), atol=1e-12
                )
                for probe in np.eye(3):
                    effect = np.outer(probe, probe)
                    np.testing.assert_allclose(
                        g.negative_swap(m, effect),
                        g.negative_swap(n, effect),
                        atol=1e-12,
                    )


def test_receipt_keeps_refusals_and_classical_coherent_controls():
    data = json.loads((g.HERE / "results.json").read_text())
    assert data["colour_classes_measured"] == [
        ["g1", "g2", "g3"],
        ["g4", "g5"],
        ["g6", "g7"],
        ["g8"],
    ]
    for lab in data["labs"]:
        for name, sets in lab["source_interventions"].items():
            assert sets["live"]["delta_far_dark"] > 2 * g.R
            for key, row in sets.items():
                assert (
                    abs(row["delta_far_dark"] - row["from_independent_clamps"])
                    < 6 * g.R
                )
                assert all(
                    v is None or abs(v[0]) < v[1]
                    for v in row["conditioned_difference_and_radius"]
                )
                h = np.array(row["public_and_blind_counts_by_input_first_last_dark"])
                assert h.shape == (2, 2, 2, 2) and np.all(h.sum(axis=(1, 2, 3)) == g.N)
                m = np.array(
                    lab["joint_monitor_source_first_last_nearopposite_fardark"][name][
                        key
                    ]
                )
                assert m.shape == (2, 2, 2, 2, 2) and np.all(
                    m.sum(axis=(1, 2, 3, 4)) == g.N
                )
            assert sets["archived"]["conditioned_difference_and_radius"][1] is None
        n, c, q = [
            lab["bell"][key]
            for key in (
                "endpoint_only",
                "Z_measured_then_exchanged",
                "coherent_exchange",
            )
        ]
        assert (
            n["bell_fidelity"] < 0.25
            and abs(c["bell_fidelity"] - 0.5) < c["simultaneous_halfwidth"]
        )
        assert (
            q["bell_fidelity"] - q["simultaneous_halfwidth"] > 0.999
            and c["equal_Z_outcome_unconditional"] == 1
        )
        for row in lab["bell"].values():
            counts = np.array(row["counts_first_last_reference_remote"])
            assert counts.shape == (4, 2, 2, 2, 3) and np.all(
                counts.sum(axis=(1, 2, 3, 4)) == g.N
            )
        for i, arms in enumerate(lab["colour"].values()):
            for kind, row in arms.items():
                bank = np.array(row["swaps_endpoint_probe_aa_bb_ab"])
                assert np.all(bank.sum(axis=(2, 3, 4)) == g.N)
                assert sum(row["joint_mode_counts"]) == g.N
                expected = 1 if kind == "intact" else 0.5
                assert abs(row["joint_mode_counts"][i] / g.N - expected) < g.R
