"""Reconstruct currents, holdout clock and shape counts without the price solver."""

from fractions import Fraction
import json
import networkx as nx
import numpy as np
from . import study as s

R = json.loads((s.HERE / "result.json").read_bytes())


def test_replay():
    s.check(s.run(), R, {}, floats=s.TOL)


def test_shapes():
    _, m, _, _, _ = s.chart()
    g = m.graph
    dist = nx.floyd_warshall_numpy(g, nodelist=range(80)).astype(int)
    # Enumerate induced copies, then check the metric using all 80 holders.
    base = g.subgraph(R["start"])
    gm = nx.algorithms.isomorphism.GraphMatcher(g.subgraph(set(g) - {19}), base)
    valid = []
    for emb in gm.subgraph_isomorphisms_iter():
        v = {i: j for j, i in emb.items()}
        x = [v[i] for i in R["start"]]
        if not np.array_equal(dist[np.ix_(x, x)], dist[np.ix_(R["start"], R["start"])]):
            continue
        valid.append(x)
    assert len(valid) == R["rigid"]["embeddings"]
    moved = [
        a for a in valid if all(i != j for i, j in zip(R["start"], a, strict=True))
    ]
    assert sorted(moved) == sorted(a for a, p in R["rigid"]["choices"])
    for a, p in R["rigid"]["choices"]:
        assert p == [
            i for i in range(80) if np.array_equal(dist[a, i], dist[R["start"], 19])
        ]
    assert all(r["changed"] for r in R["cases"][:3])
    assert not any(r["changed"] for r in R["cases"][-2:])


def test_all_pulses():
    t, _, D, f, _ = s.chart()
    pinv = np.linalg.pinv(D)
    q = np.zeros(80)
    q[[32, 17]] = -3
    q[[33, 35, 14, 15, 29, 31]] = 1
    E = pinv @ q

    def link(i, j):
        return t.seams.index(tuple(sorted((i, j))))

    X = []
    Y = []
    held = []
    requested = []
    for case in R["cases"]:
        for block in case["blocks"]:
            for row in block["rows"]:
                initial = E.copy()
                for bit, (i, j) in zip(row["word"], [(32, 70), (17, 19)], strict=True):
                    if bit == "U":
                        initial[link(i, j)] += 3
                if block["traded"]:
                    initial[link(29, 70)] -= 1 + 3 * (row["word"][0] == "U")
                charges = np.rint(D @ initial)
                J = np.zeros_like(E)
                for i, j in case["moves"]:
                    J[link(i, j)] += (charges[j] - charges[i]) * np.sign(j - i)
                    charges[i], charges[j] = charges[j], charges[i]
                np.testing.assert_allclose(D @ (initial + J), charges, atol=1e-10)
                gradient = pinv @ charges
                before = pinv @ (D @ initial)
                delta = (gradient @ gradient - before @ before) / 18
                assert abs(delta - row["stationary"]) < 1e-9
                assert abs((J + 2 * initial) @ J / 18 - row["work"]) < 1e-9
                X.append(J + 2 * initial)
                Y.append(J)
                held.append(row["held"])
                requested.append(row.get("trace"))
    # Real-space step and adjacent phase. No inverse fit or modal decomposition.
    X = np.array(X).T.copy()
    Y = np.array(Y).T
    B = np.zeros((len(f.area), X.shape[1]))
    for n in range(s.HOLD + 1):
        if n in s.SLOTS or n == s.HOLD:
            value = (X * Y).sum(axis=0) / 18
            if n == s.HOLD:
                np.testing.assert_allclose(value, held, atol=1e-9, rtol=0)
            else:
                for x, r in zip(value, requested, strict=True):
                    if r:
                        assert abs(x - r[s.SLOTS.index(n)]) < 1e-9
        B -= f.c.T @ X / 3 / f.area[:, None]
        X += f.c @ B / 3


def test_charge_and_shell():
    d = float(Fraction(R["gap"]))
    for i, c in enumerate(R["cases"]):
        for b in c["blocks"]:
            n, p, u, v = b["rows"]
            for x, y in [(n, p), (u, v)]:
                gap = x["work"] - y["work"]
                if i < 4:
                    assert abs(gap - d) < 1e-9
                elif i == 4:
                    assert gap < -0.44
                else:
                    assert gap > 0.267
                if i < 3:
                    assert x["stationary"] - y["stationary"] < -0.06898
    # Eliminate the (unknown) common squared impulse using independent endpoints.
    e = R["shell"]["error"]
    for mass in (0, 0.01, 1, 1e6):
        values = []
        for case in R["cases"][:2]:
            u, v = case["blocks"][0]["rows"][2:]
            values.append(
                [
                    (a * (a + 2 * mass) - b * b) / (2 * b)
                    for a in [u["work"] - e, u["work"] + e]
                    for b in [v["work"] - e, v["work"] + e]
                ]
            )
        assert min(values[0]) > max(values[1])


def test_projected_and_complete_prices_are_different():
    _, _, D, _, _ = s.chart()
    whole = np.linalg.pinv(D)
    z = R["rigid"]
    local, fixed, shifted = [], [], []

    def work(q):
        field = whole @ q
        return field @ field / 18

    for u, partners in z["choices"]:
        cut = np.linalg.pinv(D[u])
        for trade in (0, 1):
            for first in (0, 1):
                n = np.zeros(80)
                n[u] = [0 if first else -3, 1, 1, -3, 1, 1, -3 if first else 0, 1, 1]
                if trade:
                    n[u[6]], n[u[7]] = n[u[7]], n[u[6]]
                p = n.copy()
                p[u[3]] = 0
                a = cut @ n[u]
                b = cut @ p[u]
                local.append((a @ a - b @ b) / 18)
                for j in [19, *partners]:
                    q = p.copy()
                    q[j] = -3
                    (fixed if j == 19 else shifted).append(work(n) - work(q) + 0.5)
    assert sum(x < 0 for x in fixed) == z["fixed_negative"]
    assert sum(x > 0 for x in shifted) == z["following_positive"]
    np.testing.assert_allclose(
        [min(local), max(local), min(shifted)],
        [z["cut_min"], z["cut_max"], z["following_min"]],
        atol=1e-9,
        rtol=0,
    )
