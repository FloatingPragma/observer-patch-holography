"""Check a changed half-write with and without additional unread marks."""

import json

import numpy as np

from model.experiments.joined_seam.current_epoch import probe_blades
from model.candidate_laws.reciprocal_seam.coupled.electric_audit import (
    operator_state_tables,
)
from model.candidate_laws.reciprocal_seam.openwave.row_01.catalogue_pairs import tag


def test_receipts_and_parity():
    record = json.loads((tag.HERE / "tag.json").read_bytes())
    assert json.loads(json.dumps(tag.report())) == record
    assert record["controls"] == dict(
        reciprocal=32, matches=["0000011", "0000101", "0111011", "0111101"]
    )
    w, a, h, t = record["cases"].values()
    assert w == a
    assert w[0] == t[0] != h[0] and w[2] == t[2] != h[2]
    assert [len(set(r)) for r in w[2]] == [2, 2, 4, 4]
    assert [len(set(r)) for r in h[2]] == [1] * 4
    assert w[1] != t[1]
    assert tag.reciprocal(tag.TAG)
    # Identical parity on every stock at parent -3 in thirds.
    assert tuple(z % 2 for z in (0, 1, 1, 1, 0, -3, -3)) == tuple(
        z % 2 for z in (0, 1, 1, 1, -2, -1, -3)
    )


def test_dense_probabilities():
    # Construct all coherent amplitudes, then bucket by the modified record.
    panels = tag.panels()[1]
    charts, pulses = operator_state_tables()
    blades = np.array([np.asarray(b.evalf(), dtype=complex) for _, b in probe_blades()])
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    effects = np.array([np.kron(a, b) for a in pauli for b in pauli])
    for idx, chart in enumerate(charts):
        raw = pulses @ chart
        for arm, turn in enumerate([raw, chart.conj().T @ raw]):
            assert (
                np.max(abs(turn[:, :3, 3:])) < 1e-13
                and np.max(abs(turn[:, 3:, :3])) < 1e-13
            )
            for mode in [0, 1]:
                bit = np.array(tag.TAG[1:6]) * mode
                keys = bit[:, None] ^ bit[None, :]
                held = np.full((len(turn), 24), 0.5)
                for key in np.unique(keys):
                    part = np.where(keys == key, turn, 0)
                    identity = part.trace(axis1=1, axis2=2) / 5
                    obs = -1j * np.einsum("aij,tij->ta", blades.conj(), part) / 5
                    held += (identity.conj()[:, None] * obs).real
                assert np.max(abs(held - panels["held"][mode][idx, :, :, arm])) < 5e-12

                for route in ["same", "different"]:
                    bins = {}
                    # Opening on the vacancy side. Reversing it complements the
                    # first mark, a permutation of the independent register.
                    for i in [0, 1]:
                        for k in [0, 1]:
                            birth, trip = bit[i + 3], keys[k + 3, i + 3]
                            key = (birth ^ trip,) if route == "same" else (birth, trip)
                            block = bins.setdefault(
                                key, np.zeros((len(turn), 4), complex)
                            )
                            block[:, 2 * k + 1 - i] = (
                                turn[:, 3 + k, 3 + i] * (1 - 2 * i) / np.sqrt(2)
                            )
                    corr = sum(
                        np.einsum("ti,aij,tj->ta", b.conj(), effects, b).real
                        for b in bins.values()
                    )
                    equal = (1 + corr.reshape(len(turn), 3, 3)) / 2
                    assert (
                        np.max(abs(equal - panels[route][mode][idx, :, :, :, arm]))
                        < 5e-12
                    )


def test_comparison_outside_menu():
    charts, pulses = operator_state_tables()
    chart = next(c for c in charts if np.max(abs(c - np.eye(5))) < 1e-12)
    u = pulses[3] @ chart
    a = np.array([u[3, 4], u[4, 3]]) / np.sqrt(5)
    p = (2 - np.sqrt(3)) / 20
    assert np.allclose(abs(a) ** 2, [p, p], atol=1e-14, rtol=0)
    plus = a / np.linalg.norm(a)
    minus = plus * np.array([1, -1])
    for vec, expected in [(plus, 2 * p), (minus, 0)]:
        assert abs(abs(np.vdot(vec, a)) ** 2 - expected) < 1e-14
        assert abs(np.dot(abs(vec) ** 2, abs(a) ** 2) - p) < 1e-14
    # Single pulse on a formed pair, all four branches have positive weight.
    assert np.min(abs(u[3:, 3:])) > 0.1


def test_three_unread_values_and_ranks():
    record = tag.report()
    assert record["half_trit"] == record["cases"]["whole"]
    for a, b in tag.product(range(7), repeat=2):
        for t in (*tag.electric.repair_terms(a, b), tag.electric.swap_term(a, b)):
            assert tag.TAG[t.left] - tag.TAG[a] == tag.TAG[b] - tag.TAG[t.right]
    _, pulses = operator_state_tables()
    for trial in (0, 3):
        turn = pulses[trial]
        for q, b, m, expected in [
            (tag.WHOLE, tag.ZERO, 1, 3),
            (tag.HALF, tag.TAG, 2, 2),
            (tag.HALF, tag.TAG, 3, 3),
        ]:
            fields = {}
            for i in range(1, 6):
                for k in range(1, 6):
                    key = (q[k] - q[i], (b[k] - b[i]) % m)
                    f = fields.setdefault(key, np.zeros(25, dtype=complex))
                    f[(k - 1) * 5 + i - 1] = turn[k - 1, i - 1] / np.sqrt(5)
            rho = sum(np.outer(v, v.conj()) for v in fields.values())
            assert np.linalg.matrix_rank(rho, tol=1e-12) == (
                expected if trial == 3 else 1
            )
            if m == 1:
                ref = rho
            if m == 3:
                np.testing.assert_allclose(rho, ref, atol=1e-15)
