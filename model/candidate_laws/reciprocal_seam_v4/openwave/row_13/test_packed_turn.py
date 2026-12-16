"""Terminal sign calibration, determinant geometry and independent native replay."""

from itertools import combinations, permutations
import json
from math import sqrt

import numpy as np

from . import packed_phase, packed_turn
from ..row_26.one_visit import bases


def test_three_colour_pass_and_singlet_penalty():
    # All inputs on this ordered triple, using the actual pass criterion.
    pool = np.zeros((27, 27), complex)
    for u, v, w in permutations(bases(), 3):
        triad = np.einsum(
            "ij,jk,ki->ijk", u.conj().T @ v, v.conj().T @ w, w.conj().T @ u
        )
        hit = triad.imag.ravel() > 0
        basis = np.kron(u, np.kron(v, w))[:, hit]
        pool += basis @ basis.conj().T / 24
    cycle = np.eye(27)[np.arange(27).reshape(3, 3, 3).transpose(1, 2, 0).ravel()]
    score = 4 * np.eye(27) - 8 * pool
    np.testing.assert_allclose(
        score, 1j * (cycle - cycle.T) / sqrt(3), rtol=0, atol=2e-14
    )
    np.testing.assert_allclose(score.conj(), -score, rtol=0, atol=2e-14)
    agree = (
        sum(np.kron(u, u)[:, ::4] @ np.kron(u, u)[:, ::4].conj().T for u in bases()) / 4
    )
    np.testing.assert_allclose(
        4 * agree - np.eye(9),
        np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()],
        rtol=0,
        atol=1e-14,
    )


def test_spatial_split_and_late_window():
    # Real signed determinant products on all ten partitions.
    words = sorted(set(permutations((0, 0, 1, 1, 2, 2))))

    def sign(w, ids):
        i, j, k = (w[x] for x in ids)
        return (j - i) * (k - i) * (k - j) // 2

    rows = []
    for j, k in combinations(range(1, 6), 2):
        ids = [0, j, k]
        others = sorted(set(range(6)) - set(ids))
        rows.append([sign(w, ids) * sign(w, others) for w in words])
    d = np.array(rows)
    assert np.linalg.matrix_rank(d) == 5
    # Restrict the common-basis repetition effect and the 3,4 swap.
    repeated = np.array([len(set(w[:3])) < 3 for w in words])
    swap = [words.index(w[:2] + w[2:4][::-1] + w[4:]) for w in words]
    assert d[0] @ d[0] == 36 and d[0] @ d[0, swap] == 12
    gram = d @ d.T
    assert np.array_equal(
        48 * (d[:, repeated] @ d[:, repeated].T),
        36 * gram - np.outer(gram[:, 0], gram[0]),
    )
    denom = sum((6**i - 1) // 5 for i in range(1, 8))
    assert denom == 67183 and (3 - sqrt(5)) / (8 * denom) > 1.42e-6


def test_enclosed_record():
    saved = json.loads(packed_turn.OUT.read_bytes())
    assert saved == packed_turn.receipt()
    for row in saved["records"].values():
        re, im = row["phase_differences"]
        assert re > 9 * 10**9 and im < -15 * 10**9


def test_orthonormal_basis_native_gates():
    saved = json.loads(packed_turn.OUT.read_bytes())
    layers = saved["guide"]["layers"]
    for side, entry in saved["records"].items():
        data, signs, x = packed_phase.prepare(side)
        x = x[:, :, :4].copy()
        words, _, _, cuts = data
        keep = (words[:, 0] != 0) & (words[:, -1] != 0)
        phase = np.exp(-1j * (cuts[:, :-1] ** 2).sum(1) / 108)[:, None, None]
        turns = [(np.eye(5) + 1j * s) / (1 + 1j) for s in signs]
        gates = [packed_phase.motion.gate(k, data, turns) for k in range(11)]
        for layer in layers * 2 + layers[:1]:
            x *= phase
            for k in layer:
                gates[k](x)
        # Reorder 1,2,6 as the first three ranks before applying the cycle.
        u = signs[2] @ signs[3] @ signs[4]
        cycle = u.T @ signs[1] @ signs[0] @ u
        obs = 1j * (cycle - cycle.T) / sqrt(3)
        y = x[keep]
        b = y.reshape(-1, 4)
        j = b.conj().T @ b
        o = b.conj().T @ (obs @ y).reshape(-1, 4)
        for key, z in [("spread", j), ("signed", o), ("joint_pass", j / 2 - o / 8)]:
            expected = np.array(entry[key]) @ np.array([1, 1j]) / saved["scale"]
            np.testing.assert_allclose(z, expected, rtol=0, atol=1e-10)
        assert np.linalg.eigvalsh(o)[0] > 0.043
        floor = 0.21 if side == "N" else 0.22
        assert np.linalg.eigvalsh(o - floor * j)[0] > 0.002
        # Extract both pass contrasts directly, and erase placement coherence.
        rates = []
        for phase in (1, -1, 1j, -1j):
            v = np.array([1, phase, 0, 0]) / sqrt(2)
            evolved = y @ v
            aligned = np.sum(abs(evolved) ** 2)
            assert abs(aligned - v.conj() @ np.diag(np.diag(j)) @ v) < 1e-10
            rates.append(aligned / 2 - np.vdot(evolved, evolved @ obs.T).real / 8)
        changes = [rates[0] - rates[1], rates[2] - rates[3]]
        np.testing.assert_allclose(
            changes,
            np.array(entry["phase_differences"]) / saved["scale"],
            rtol=0,
            atol=1e-10,
        )
        erased = np.diag(j / 2 - o / 8)[:2].mean()
        np.testing.assert_allclose(
            np.mean(np.reshape(rates, (2, 2)), axis=1), erased, rtol=0, atol=1e-10
        )
