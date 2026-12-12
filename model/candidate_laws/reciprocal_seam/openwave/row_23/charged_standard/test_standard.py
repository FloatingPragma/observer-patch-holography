"""Reprice actual whole swaps from real stationary seam currents and all spatial lines."""

from fractions import Fraction as F
import json
import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_23.charged_standard import (
    study as s,
)

REPORT = json.loads((s.HERE / "result.json").read_text())


def test_replay():
    assert s.compute() == REPORT


def test_bills():
    t, c, _, d, _, _ = s.acquire.chart(1)
    D = d.toarray()
    # The least-norm flow, independent of the grounded inverse.
    inverse = np.linalg.pinv(D)
    k, V = np.linalg.eigh(D @ D.T)
    k, V = k[1:], V[:, 1:]
    pole = float(F(REPORT["resistance"]))
    aux = (V / (pole + k)) @ V.T
    g = nx.Graph(t.seams)

    def core(i):
        h = 9 if i == -1 else i
        q = np.zeros(80)
        q[h] = -3
        q[list(g[h])] = 1
        if i == -1:
            q[37] = 0
            q[78] = 1
        return q

    for name, prices in REPORT["standard_prices"].items():
        q = core(int(name))
        E = inverse @ q
        check = np.array([E @ E, E @ E + q @ aux @ q, E @ E + q @ q / 4]) / 18
        np.testing.assert_allclose(
            check, [float(F(x)) for x in prices], atol=1e-13, rtol=0
        )
    for i, j, a, b, *raw in REPORT["reports"]:
        values = []
        for h in (i, j):
            q = core(h)
            q[[a, 19, 45]] = 1
            q[12] = -3
            before = inverse @ q
            assert np.linalg.norm(c.T @ before) < 1e-12
            after = before.copy()
            after[t.seams.index((a, b))] -= 1
            out = q.copy()
            out[a], out[b] = out[b], out[a]
            np.testing.assert_allclose(D @ after, out, atol=1e-12, rtol=0)
            direct = (after @ after - before @ before) / 18
            assert q @ q == out @ out
            values.extend([direct, direct + (out @ aux @ out - q @ aux @ q) / 18])
        np.testing.assert_allclose(
            values, np.array(raw) / REPORT["unit"], atol=6e-13, rtol=0
        )


def test_next_standard():
    t, _, _, d, _, _ = s.acquire.chart(1)
    g = nx.Graph(t.seams)
    left = np.linalg.pinv(d.toarray())
    # Search every single tip displacement on every fully enrolled center.
    contenders = []
    for h in g:
        if len(g[h]) == 3:
            for u in g[h]:
                for v in set(g) - {h, *g[h]}:
                    e = left[:, u] - left[:, v]
                    contenders.append((float(e @ e), h, u, v))
    contenders.sort()
    assert contenders[3][0] < 2 / 3 and contenders[4][0] - contenders[3][0] > 1e-5
    assert (
        sorted([h, u, v] for _, h, u, v in contenders[:4]) == REPORT["next_placements"]
    )
    assert abs(contenders[0][0] - float(F(REPORT["resistance"]))) < 1e-12


def test_identification():
    t, _, _, d, _, _ = s.acquire.chart(1)
    g = nx.Graph(t.seams)
    N = d.toarray()
    # Use left singular vectors as a second spatial basis.
    V, r, _ = np.linalg.svd(N, full_matrices=False)
    V, r = V[:, :79], r[:79]
    A = []
    for i, j, a, b, *_ in REPORT["reports"]:
        assert g.has_edge(a, b)
        if j != -1:
            col = V[i] - V[j]
        else:
            col = (V[78] - V[37]) / r**2
        A.append((V[a] - V[b]) * col / 9)
    A = np.array(A)
    floor = (V[1] * r) ** 2 / 18

    def rank(M):
        return np.linalg.matrix_rank(M, tol=1e-10)

    assert [rank(A[:176]), rank(A), rank(np.vstack([A, floor]))] == [77, 78, 79]
    assert np.max(abs(A @ r**2)) < 1e-12
    p = np.array(REPORT["reports"])[:, 4:] / s.UNIT
    for z, key in enumerate(["law", "inserted_pole", "contact"]):
        j = z % 2
        q = p[:, j] - p[:, j + 2]
        matrix = np.vstack([A, floor])
        y = np.r_[q, float(F(REPORT["standard_prices"]["1"][z]))]
        answer = np.linalg.lstsq(matrix, y, rcond=None)[0]
        column = REPORT["analysis"]["columns"].index(key)
        np.testing.assert_allclose(
            answer[::-1],
            np.array(REPORT["analysis"]["spectrum"])[:, column],
            atol=1e-8,
            rtol=0,
        )
    assert np.any(np.abs(p[:176, 1] - p[:176, 3]) > 0.004)
    assert np.max(abs(p[:176, 0] - p[:176, 2])) == 0
