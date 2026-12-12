"""Independent triple census, transverse field recurrence and correlated controls."""

import argparse
import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import isqrt
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ..paired_release.audit_controls import chart
from ..released_field.complete_sphere import MANIFESTS, enrollment


def audit(archive):
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions")
    base = Path(__file__).resolve().parent.parent
    receipt = json.loads((base / "uniform_release/readings.json").read_text())
    assert receipt["level1_manifest_sha256"] == MANIFESTS["level1"]
    assert (
        sha256((archive / "level1/level1-seed2026120113.npz").read_bytes()).hexdigest()
        == receipt["sphere_sha256"]
    )
    g = enrollment(archive)
    n = len(g)
    edges = sorted(g.edges)
    D = sp.zeros(n, len(edges))
    for j, (a, b) in enumerate(edges):
        D[a, j] = 1
        D[b, j] = -1
    # This inverse uses a rank-one correction instead of removing one owner.
    H = (D * D.T + sp.ones(n)).inv(method="DM")
    R = np.array(
        [[F(H[i, i] + H[j, j] - 2 * H[i, j]) for i in g] for j in g], dtype=object
    )
    M = 10**8
    A = np.array(R * M // 1, dtype=np.int64)
    assert 0 <= A.min() and A.max() < 10**10
    np.fill_diagonal(A, 10**11)

    def within(t):
        return sum(R[i, j] for h in t for i, j in combinations(h, 2))

    def work(t, p):
        S = sum(t, ())
        if p < 0:
            return (8 * within(t) + sum(R[i, j] for i, j in combinations(S, 2))) / 162
        return (within(t) + 3 * sum(R[i, p] for i in S)) / 54

    T = np.array(list(combinations(g, 3)))
    a, b, c = T.T
    loc = A[a, b] + A[a, c] + A[b, c]
    Z = A[T].sum(axis=1)

    def run(p, bound):
        """Three local lower sums, each in twice the scaled work units."""
        U = 162 if p < 0 else 54
        cap = (
            18 * loc + np.partition(Z, 5, axis=1)[:, :6].sum(axis=1)
            if p < 0
            else 2 * loc + 6 * A[p, T].sum(axis=1)
        )
        L = 2 * U * M * bound // 1
        # Each of the other two triples contributes at least cap.min().
        idx = np.argsort(cap)
        idx = idx[cap[idx] <= L - 2 * cap.min()]
        t = T[idx]
        q = cap[idx]
        leaf = 0
        win = {}
        if len(t) < 3:
            return len(t), 0, {}
        for i in range(len(t) - 2):
            if 3 * q[i] > L:
                break
            for j in range(i + 1, len(t) - 1):
                if q[i] + 2 * q[j] > L:
                    break
                if not set(t[i]).isdisjoint(t[j]):
                    continue
                h = np.searchsorted(q, L - q[i] - q[j], side="right")
                k = np.arange(j + 1, h)
                if k.size == 0:
                    continue
                k = k[np.all(np.isin(t[k], np.r_[t[i], t[j]], invert=True), axis=1)]
                if p < 0 and k.size:
                    # Replace the six-nearest relaxation with the actual other vertices.
                    u, v = idx[i], idx[j]
                    d = (
                        9 * (loc[u] + loc[v] + loc[idx[k]])
                        + Z[u, T[v]].sum()
                        + (Z[u] + Z[v])[t[k]].sum(axis=1)
                    )
                    k = k[2 * d <= L]
                for r in k:
                    layout = tuple(tuple(int(v) for v in arr) for arr in t[[i, j, r]])
                    assert len(set(sum(layout, ()))) == 9 and p not in sum(layout, ())
                    x = work(layout, p)
                    leaf += 1
                    flag = nx.is_connected(g.subgraph(sum(layout, ())))
                    if flag not in win or x < win[flag][0]:
                        win[flag] = x, layout, p
        return len(t), leaf, win

    NN = run(-1, F(61, 100))
    Cc = [run(p, F(601, 1000)) for p in g]
    Cp = {key: min(v[2][key] for v in Cc if key in v[2]) for key in [False, True]}
    assert NN[1] == 235 and sum(v[1] for v in Cc) == 4
    for sector, win in enumerate((NN[2], Cp)):
        line = json.loads(
            (
                base
                / ("charged_floor" if sector else "neutral_floor")
                / "readings.json"
            ).read_text()
        )
        if not sector:
            line = line["equal"]
        assert win[False][0] == F(line["minimum_work"])
        assert win[True][0] == F(line["source_work"])
        print("floor", sector, win[True], win[False], flush=True)

    # Recompute the release in face coordinates for all four probe/host pairs.
    sides, areas = chart(archive, g)
    spec = json.loads((base / "uniform_source/readings.json").read_bytes())
    pre = json.loads((base / "gradient_release/impulses.json").read_bytes())
    post = json.loads((base / "uniform_release/word.json").read_bytes())
    Aface = sp.diag(*(sp.Rational(v, 6) for v in areas))
    C = sp.zeros(len(edges), len(areas))
    for i, e in enumerate(edges):
        a, b = sides[e]
        C[i, a] += 1
        C[i, b] -= 1
    tree = nx.Graph(spec["tree"])
    p = 37

    def current(v):
        a = sp.zeros(len(edges), 1)
        for u, w in pairwise(nx.shortest_path(tree, v, p)):
            a[edges.index(tuple(sorted((u, w))))] = 1 if u < w else -1
        return a

    old = sp.Matrix([-3, 1, 1, 0, 1, 1, -3, 1, 1])
    L = C.T * C

    def basis(sites):
        J = sp.Matrix.hstack(*(current(v) for v in sites))
        return (L + sp.ones(len(areas))).inv(method="DM") * C.T * J

    X0 = basis(pre["sites"]) * old
    X = basis(post["addresses"])
    Y = sp.zeros(len(areas), 11)
    Phi = sp.zeros(*Y.shape)
    for t in range(-10, 11):
        if t <= 0:
            Y[:, 0] -= sp.Matrix(pre["impulses"][-t]).T * old
        if t == 0:
            Y += (-X0).row_join(X)
        if t >= 0:
            Y[:, 1:] += sp.Matrix(post["post"][t]).T
        if t < 10:
            Phi -= L * Y / 3
            Y += Aface.inv() * Phi / 3
    B = Aface.inv() * Phi
    T = Y.T * L * Y + Phi.T * B - Y.T * L * B / 3
    K = (-X0).row_join(X)
    Z0 = K.T * L * K
    program = tuple(post["addresses"])
    assert len(receipt["outcomes"]) == 4
    for row in receipt["outcomes"]:
        layout = tuple(row["layout"])
        sel = [layout.index(j) for j in program]
        E = []
        W = []
        O = []
        for pos in product(range(3), repeat=3):
            for minor in range(3):
                q = [1] * 9 + [-3 * row["charge"]]
                for j in range(3):
                    q[j * 3 + pos[j]] = -3 * (
                        row["charge"] if j == minor else 1 - row["charge"]
                    )
                v = sp.Matrix([1] + [q[i] for i in sel])
                E.append(F((v.T * T * v)[0]))
                W.append(
                    -sum(
                        R[layout[i], layout[j]] * q[i] * q[j]
                        for i, j in combinations(range(10), 2)
                    )
                    / 18
                )
                O.append(F((v.T * Z0 * v)[0]))
        assert max(E) < F(1, 400) and max(E) <= F(row["uniform_residual_upper"]) ** 2
        assert sum(W) / 81 == F(row["minimum_gradient"])
        assert (sum(W) + sum(E) / 18) / 81 == F(row["released_work"])
        assert (sum(W) + sum(O) / 18) / 81 == F(row["unshaped"])
        sector = row["charge"]
        win = Cp if sector else NN[2]
        assert F(row["unshaped"]) > win[False][0]
        if layout == tuple(spec["positive" if sector else "neutral"]["sites"]):
            assert F(row["minimum_gradient"]) == win[True][0]
            assert F(row["released_work"]) < win[False][0]
        else:
            assert F(row["released_work"]) > win[False][0]
        print(
            layout,
            row["charge"],
            float(max(E) ** 0.5),
            float(F(row["released_work"])),
            float(F(row["unshaped"])),
        )

    u = sp.Matrix(areas) / 6
    U = sp.diag(*u)
    J = (L + u * u.T).inv(method="DM")

    for test in (L - U / 48 + u * u.T, 9 * U - L):
        triangle, pivot = test.LDLdecomposition(hermitian=False)
        assert triangle * pivot * triangle.T == test and all(
            v > 0 for v in pivot.diagonal()
        )

    def root(t):
        return F(isqrt((10**16 * t) // 1), 10**8)

    @cache
    def vis(i, j, k):
        """Conservative path overlap. Keep the full 1/20 residual tolerance."""
        d = sp.zeros(len(edges), 1)
        for a, b in pairwise(min(nx.all_shortest_paths(g, min(i, j), max(i, j)))):
            d[edges.index(tuple(sorted((a, b))))] = k if a < b else -k
        x = J * C.T * d
        p = F((x.T * L * x)[0])
        z = F((x.T * U * x)[0])
        v = root(p * (z + p / 27)) / 72 + F(1, 10**8)
        b = root(v) + F(1, 10**8) + F(1, 30)
        return max(F(0), 1 - b * b)

    def adversary(s, sit):
        """Change conditional correlations without changing one-owner frequencies."""
        W = list(product(range(3), repeat=4))
        q = {}
        H = {}
        for w in W:
            t = [1] * 9 + [-3 * s]
            for j, k in enumerate(w[:3]):
                t[3 * j + k] = -3 * (s if j == w[3] else 1 - s)
            q[w] = t
            H[w] = (
                -sum(
                    t[i] * t[j] * R[sit[i], sit[j]]
                    for i, j in combinations(range(10), 2)
                )
                / 18
            )
        # Project away the constant and all single-position terms at fixed minority.
        Z = {}
        for w in W:
            sub = [a for a in W if w[3] == a[3]]
            Z[w] = (
                H[w]
                + 2 * sum(H[a] for a in sub) / 27
                - sum(H[a] for a in sub for i in range(3) if a[i] == w[i]) / 9
            )
        P = {w: (1 - F(4, 5) * Z[w] / max(Z.values())) / 81 for w in W}
        assert all(
            sum(P[w] for w in W if (w[3], w[i]) == (a, b)) == F(1, 9)
            for a, b, i in product(range(3), repeat=3)
        )
        assert min(P.values()) > 0 and not nx.is_connected(g.subgraph(sit[:9]))
        # Each transposition pairs all 48 signed colour words bijectively.
        bypair = {}
        for w in W:
            for a in W:
                if sum(x != y for x, y in zip(a, w)) != 1:
                    continue
                i, j = [i for i in range(10) if q[w][i] != q[a][i]]
                v = vis(sit[i], sit[j], abs(q[w][i] - q[w][j]))
                bypair[i, j] = bypair.get((i, j), 0) + root(P[w] * P[a]) * v
        score = sum(bypair.values())
        inside = [v for (i, j), v in bypair.items() if i // 3 == j // 3]
        energy = sum(P[w] * H[w] for w in W)
        shift = max(
            abs(sum((P[w] - F(1, 81)) * q[w][i] * q[w][j] for w in W))
            for i, j in combinations(range(10), 2)
        )
        assert score > 7 and score - sum(inside) > 1 and min(inside) > 0 and shift > 0
        assert len(inside) == 9 and len(bypair) == 36
        assert all(
            sum((P[w] - F(1, 81)) * q[w][i] * q[w][j] for w in W) == 0
            for i, j in combinations(range(10), 2)
            if i // 3 == j // 3 or j == 9
        )
        assert energy + F(1, 7200) < (Cp if s else NN[2])[True][0]
        print(
            "control",
            s,
            energy,
            *map(float, (energy, score, min(inside), score - sum(inside), shift)),
        )

    adversary(0, (9, 37, 78, 10, 36, 74, 6, 7, 20, 39))
    adversary(1, (37, 39, 78, 6, 7, 20, 8, 10, 11, 9))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    audit(p.parse_args().archive)
