"""Verify all dressed moves and compare to simultaneous matrix exponentials."""

from itertools import permutations
import json
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.mobility import (
    check as m,
)


def test_dressed_edges_and_receipts():
    assert m.run() == json.loads((m.HERE / "readings.json").read_text())
    labels = {-3: 5, 1: 1, 0: 0}
    assert len(m.WORDS) == 60
    for w in m.WORDS:
        for edge, (a, b) in enumerate(m.EDGES):
            x, y = labels[w[a]], labels[w[b]]
            incoming = list(m.flux(w))
            (ordinary,) = repair_terms(x, y, incoming[edge])
            assert (ordinary.left, ordinary.right, ordinary.flux) == (
                x,
                y,
                incoming[edge],
            )
            t = swap_term(x, y, incoming[edge])
            incoming[edge] = t.flux
            assert tuple(incoming) == m.flux(m.swap(w, a, b))
    assert len(set(permutations(m.HOME))) == len(m.WORDS)


def test_full_probabilities():
    data = json.loads((m.HERE / "readings.json").read_text())
    words = np.asarray(m.WORDS)
    before = words.copy()
    H = np.zeros((60, 60))
    for i, j in m.EDGES:
        after = before.copy()
        after[:, [i, j]] = after[:, [j, i]]
        H += (np.eye(60) - np.all(after[:, None] == before[None, :], axis=2)) / 2
    # The shortest sequence contains seven off-diagonal exchanges.
    a, b = map(m.WORDS.index, (m.HOME, m.AWAY))
    assert all(np.linalg.matrix_power(-2 * H, k)[a, b] == 0 for k in range(7))
    assert np.linalg.matrix_power(-2 * H, 7)[a, b] == 36
    D = np.zeros((6, 5))
    for k, (i, j) in enumerate(m.EDGES):
        D[i, k] = 1
        D[j, k] = -1
    F = words @ np.linalg.pinv(D.T)
    np.testing.assert_allclose(F, [m.flux(w) for w in m.WORDS], atol=1e-13)
    # Two algebraic controls inside the allowed covariance range.
    proj = np.eye(5) - np.linalg.pinv(D[:2]) @ D[:2]
    mean = np.nonzero(words)[1].reshape(60, 4)
    radii = np.array(data["hops"])[mean].mean(axis=1)
    assert radii[a] == 4.25 and radii[b] == 5.25
    for row in data["home_to_away"]:
        t, s = row["exposures"]
        U = expm(-1j * t * H)
        V = expm(-1j * s * H)
        for factor in (0, 30):
            delta = (F[:, None] - F[None, :]) @ proj
            vis = np.exp(-factor * (delta**2).sum(axis=2) / (2 * 54**2))

            def read(i, A, B, branch):
                E = F + branch * np.array([1, 0, -1, -1, 0]) / 513
                z = A[:, i] * np.exp(-1j * (E * E).sum(axis=1) / 108)
                prob = np.diag(B @ (np.outer(z, z.conj()) * vis) @ B.conj().T).real
                assert abs(sum(prob) - 1) < 1e-12
                return prob

            p0 = read(a, U, V, 0)
            p1 = read(a, U, V, 1)
            assert abs(p1[b] - read(b, V, U, 1)[a]) < 1e-14
            z = (p1 - p0) / 2
            for key, value in dict(
                parked_transfer=p0[b],
                change_transfer=z[b],
                parked_spread=p0 @ (radii - radii[a]),
                change_spread=z @ radii,
            ).items():
                low, high = row[key]
                assert low <= value * 1e12 <= high
