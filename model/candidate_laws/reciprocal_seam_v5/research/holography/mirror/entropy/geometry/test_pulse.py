"""Cross-check the signed response with sector exponentials and a real two-axis control."""

import json
from itertools import product

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.entropy import (
    arm,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.entropy.geometry import (
    pulse as p,
)
from scipy.linalg import expm


def test_files_and_rank():
    report, data = p.result()
    for path, receipt in (("receipt", report), ("counts", data)):
        assert json.loads(json.dumps(receipt)) == json.loads(
            (p.HERE / f"{path}.json").read_text()
        )
    for v in report["ranks"].values():
        assert v["exact_full_rank"] == 33
        assert v["min_extra_entry_margin"] > 6.8e-5
    assert report["screen"]["max_error"] < 0.000062


def cut(key):
    groups = {}
    for (word, field, tape), z in arm.launch(key).items():
        assert not any(field)
        v = groups.setdefault((tape, word[2]), np.zeros(3, complex))
        v["VNF".index(arm.labels(word))] += z
    return sum(np.outer(row, row.conj()) for row in groups.values())


def test_sector_response_and_commutator():
    # Independent native primary, spectator traces, sector exponentials and tangent.
    density = np.array([np.kron(cut(a), cut(b)) for a, b in p.MENU])
    rates = np.zeros((len(p.MENU), 10, 5, 2))
    slopes = np.zeros((len(p.MENU), 10, 5))
    for n in range(3):
        s = p.ins.native(p.ins.FIVE, [4] * n + [0] * (5 - n))
        gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
        one = gates[3] @ gates[2] @ gates[1] @ gates[0]
        steps = [np.linalg.matrix_power(one, j) for j in range(10)]
        valid = [
            (
                3 * i + j,
                s.words.index(
                    tuple(4 * int(b) for b in (i == 2, i == 1, False, j == 1, j == 2))
                ),
            )
            for i, j in product(range(3), repeat=2)
            if int(i > 0) + int(j > 0) == n
        ]
        small, large = zip(*valid, strict=True)
        rho = density[:, small, :][:, :, small]
        for col, (early, edge) in enumerate(p.INPUTS):
            gate = gates[edge]
            gen = s._generator((edge,)) / (np.pi / 4)
            entry = steps[early][:, large]
            for r, (later, site) in enumerate(p.STOPS):
                after = steps[later - early][[w[site] > 0 for w in s.words]]
                for sign, taps in enumerate([1, 3]):
                    m = after @ np.linalg.matrix_power(gate, taps) @ entry
                    rates[:, r, col, sign] += np.einsum(
                        "tij,ji->t", rho, m.conj().T @ m
                    ).real
                m = after @ entry
                dot = -1j * after @ gen @ entry
                slopes[:, r, col] += (
                    2 * np.einsum("tij,ji->t", rho, m.conj().T @ dot).real
                )
    exact = p.exact().astype(float)
    np.testing.assert_allclose(rates, exact, atol=2e-13, rtol=0)
    np.testing.assert_allclose(slopes, p.gains(exact), atol=2e-13, rtol=0)


def test_clock_and_gain_independent_control():
    # Free null pencil in constant curvature. Arbitrary rotations and detector gains.
    launches = [np.eye(2)[:, int(k == 3)] for _, k in p.INPUTS]
    angles = [np.eye(2)[int(k == 3)] for _, k in p.ARMS]

    def response(lens):
        return np.array(
            [
                [
                    (b - a) * (v @ lens @ u)
                    for (a, _), u in zip(p.INPUTS, launches, strict=True)
                ]
                for (b, _), v in zip(p.ARMS, angles, strict=True)
            ]
        )

    basis = np.array([[2.0, 0.3], [-0.1, 0.9]])
    X = response(basis)
    X = np.diag([0.8, 2.0, 3.0, 4.0, 9.0]) @ X @ np.diag([3.0, 1.2, 0.7, 4.0, 1.0])
    assert np.linalg.matrix_rank(X) == 4
    for j in [1, 3]:
        assert abs(np.linalg.det(X[:2, j : j + 2])) > 0.1
    # One extra independent response at the only redundant output splits the rank.
    Y = X.copy()
    Y[-1, 0] += 0.1
    assert np.linalg.matrix_rank(Y) == 5


def test_frozen_volume_and_stationary_positive_control():
    exact = p.gains(p.exact()).astype(float)
    a, b = [p.signed(exact[:25, :2, j : j + 2]) for j in (1, 3)]
    M = np.array([[(v[1] - v[2]) / np.sqrt(2), v[3]] for v in [a, b]]) / np.array(
        [[a[0]], [b[0]]]
    )
    assert np.linalg.svd(M, compute_uv=False)[-1] / np.sqrt(2) > 1.14
    # Area slopes with a common nuisance volume and different global scales pass.
    s = np.array([1.0, 1.0, 0.0])
    volume = np.array([1.0, 2.0, 3.0])
    gradients = np.array([(-s + 4 * volume) / 3.0, (-s - 2 * volume) / 5.0])
    assert np.linalg.matrix_rank(np.vstack((s, gradients))) == 2
    u = np.cross(s, volume)
    np.testing.assert_allclose(gradients @ u, 0, atol=1e-14)
    # Nonzero chamber motion can leave both determinant slopes stationary.
    assert np.linalg.norm(gradients) > 1
