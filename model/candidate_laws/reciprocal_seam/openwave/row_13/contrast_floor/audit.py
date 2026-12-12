"""Independent exact face-coordinate check of the compensated contact criterion."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import isqrt, lcm
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ..paired_release.audit_controls import chart
from ..released_field.complete_sphere import MANIFESTS, enrollment

BASE = Path(__file__).resolve().parent.parent
TAGS = list(product(range(3), repeat=4))
LOSS = F(1, 10**6)


def read(rel):
    return json.loads((BASE / rel).read_bytes())


def root(x, upper=False):
    scale = 10**12
    m = isqrt(x.numerator * scale**2 // x.denominator)
    return F(m + int(upper), scale)


def assignment(w, s):
    q = [1] * 9 + [-3 * s]
    for j, k in enumerate(w[:3]):
        q[3 * j + k] = -3 * (s if j == w[3] else 1 - s)
    assert sum(q) == 0 and sum(max(0, x) for x in q) == 6
    return tuple(q)


def contacts(q):
    # Infer the graph by actually swapping each pair, including the probe.
    index = {x: i for i, x in enumerate(q)}
    assert len(index) == 81
    A = np.zeros((81, 81), dtype=np.int64)
    for i, x in enumerate(q):
        for a, b in combinations(range(10), 2):
            y = list(x)
            y[a], y[b] = y[b], y[a]
            j = index.get(tuple(y))
            if j is not None and j != i:
                assert b < 9
                A[i, j] += 1
    for i, x in enumerate(TAGS):
        for j, y in enumerate(TAGS):
            assert A[i, j] == (sum(a != b for a, b in zip(x, y)) == 1)
    # Since A is symmetric and fixes the constants with eigenvalue 8,
    # this polynomial excludes eigenvalues above 5 on the complement.
    assert (A == A.T).all() and (A.sum(axis=0) == 8).all()
    eye = np.eye(81, dtype=np.int64)
    poly = eye
    for v in (5, 2, -1, -4):
        poly = poly @ (A - v * eye)
    assert (poly == 24).all()  # (8-5)(8-2)(8+1)(8+4) / 81
    return list(zip(*np.where(A)))


def replay(archive, g, edges, D, H):
    sides, areas = chart(archive, g)
    a = sp.Matrix(areas) / 6
    area = sp.diag(*a)
    inv = area.inv()
    C = sp.zeros(len(edges), len(areas))
    for i, e in enumerate(edges):
        u, v = sides[e]
        C[i, u] += 1
        C[i, v] -= 1
    L = C.T * C
    assert D * C == sp.zeros(len(g), len(areas))
    for mat in (L - sp.Rational(119, 100) * area + a * a.T, 9 * area - L):
        tri, piv = mat.LDLdecomposition(hermitian=False)
        assert tri * piv * tri.T == mat and all(x > 0 for x in piv.diagonal())
    assert F(119, 100) * (1 - F(119, 3600)) > F(107, 100) ** 2
    spec = read("uniform_source/readings.json")
    pre = read("gradient_release/impulses.json")
    post = read("uniform_release/word.json")
    tree = nx.Graph(spec["tree"])
    assert nx.is_tree(tree)

    def current(v):
        col = sp.zeros(len(edges), 1)
        for u, w in pairwise(nx.shortest_path(tree, v, 37)):
            col[edges.index(tuple(sorted((u, w))))] = 1 if u < w else -1
        return col

    solve = (L + sp.ones(len(areas))).inv(method="DM") * C.T

    def basis(sites):
        J = sp.Matrix.hstack(*(current(v) for v in sites))
        X = solve * J
        assert C * X + D.T * H * D * J == J
        return X

    old = sp.Matrix([-3, 1, 1, 0, 1, 1, -3, 1, 1])
    assert tuple(pre["sites"]) == (0, 3, 16, 4, 7, 8, 9, 6, 11)
    X0 = basis(pre["sites"]) * old
    program = tuple(post["addresses"])
    X = basis(program)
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
            Y += inv * Phi / 3
    B = inv * Phi
    T = Y.T * L * Y + Phi.T * B - Y.T * L * B / 3
    # Rebuild the detector columns by propagating each impulse independently
    # with the corresponding power of the free map.
    identity = sp.eye(len(areas))
    free = (
        (identity - inv * L / 9).row_join(inv / 3).col_join((-L / 3).row_join(identity))
    )
    metric = L.row_join(-L * inv / 6).col_join((-inv * L / 6).row_join(inv))
    assert free.T * metric * free == metric
    power = sp.eye(free.rows)
    response = sp.zeros(free.rows, 10)
    for t in reversed(range(11)):
        pulse = sp.Matrix(post["post"][t]).T
        response += power[:, : len(areas)] * pulse
        if t:
            power = free * power
    response += power[:, : len(areas)] * X
    assert response == Y[:, 1:].col_join(Phi[:, 1:])
    return program, T, spec


def one_block(charges, gradient):
    den = lcm(*(int(x.q) for x in gradient))
    mat = np.array(
        [[int(v * den) for v in row] for row in gradient.tolist()], dtype=object
    )
    f = np.array(charges, dtype=object) @ mat.T
    gap = 0
    for i in range(len(f)):
        z = (f[i] - f[:i]) % den
        res = np.minimum(z, den - z)
        gap += int(np.sum(res * res))
    return F(gap, den**2 * 81**2 * 18)


def control(g, s, prices, adj):
    sit = [(9, 37, 78, 10, 36, 74, 6, 7, 20, 39), (37, 39, 78, 6, 7, 20, 8, 10, 11, 9)][
        s
    ]
    assert not nx.is_connected(g.subgraph(sit[:9]))
    h = prices(sit)
    z = []
    for i, w in enumerate(TAGS):
        sub = [j for j, a in enumerate(TAGS) if w[3] == a[3]]
        z.append(
            h[i]
            + 2 * sum(h[j] for j in sub) / 27
            - sum(h[j] for j in sub for k in range(3) if w[k] == TAGS[j][k]) / 9
        )
    p = [(1 - F(4, 5) * v / max(z)) / 81 for v in z]
    assert min(p) > 0 and sum(p) == 1
    return sum(x * y for x, y in zip(p, h)), sum(
        root(p[i] * p[j], True) for i, j in adj
    )


def audit(archive):
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions")
    src = read("uniform_release/readings.json")
    assert src["level1_manifest_sha256"] == MANIFESTS["level1"]
    digest = sha256(
        (archive / "level1/level1-seed2026120113.npz").read_bytes()
    ).hexdigest()
    assert digest == src["sphere_sha256"]
    g = enrollment(archive)
    edges = sorted(g.edges)
    D = sp.zeros(len(g), len(edges))
    for j, (a, b) in enumerate(edges):
        D[a, j] = 1
        D[b, j] = -1
    H = (D * D.T + sp.ones(len(g))).inv(method="DM")
    R = {(i, j): F(H[i, i] + H[j, j] - 2 * H[i, j]) for i in g for j in g}
    assert min(R.values()) == 0 and max(R.values()) < 6
    print(src["level1_manifest_sha256"], digest, "Rmax", float(max(R.values())))
    program, T, spec = replay(archive, g, edges, D, H)
    for s, name in enumerate(("neutral", "positive")):
        layout = tuple(spec[name]["sites"])
        (row,) = [
            x
            for x in src["outcomes"]
            if x["charge"] == s and tuple(x["layout"]) == layout
        ]
        charges = [assignment(w, s) for w in TAGS]
        adj = contacts(charges)

        def prices(sites, charges=charges):
            return [
                -sum(
                    R[sites[i], sites[j]] * q[i] * q[j]
                    for i, j in combinations(range(10), 2)
                )
                / 18
                for q in charges
            ]

        vec = sp.Matrix([[1] + [q[layout.index(a)] for a in program] for q in charges])
        gram = vec * ((T + T.T) / 2) * vec.T
        n = [F(gram[i, i]) for i in range(81)]
        diff = [n[i] + n[j] - 2 * F(gram[int(i), int(j)]) for i, j in adj]
        assert min(n) >= 0 and len(diff) == 648 and min(diff) >= 0
        deficit = sum(diff) / (81 * 18)
        assert 0 < deficit < LOSS
        gradient = sum(prices(layout)) / 81
        W = gradient + sum(n) / (81 * 18)
        assert gradient == F(row["minimum_gradient"]) and W == F(row["released_work"])
        old = read(("charged_floor" if s else "neutral_floor") + "/readings.json")
        floor = F((old if s else old["equal"])["minimum_work"])
        lo = root(floor * (1 - LOSS / 3)) - root(4 * LOSS, True)
        assert lo > 0 and lo**2 - W > (F(13, 1000), F(4, 1000))[s]
        one = gradient + one_block(charges, D.T * H[:, list(layout)])
        cost, score = control(g, s, prices, adj)
        assert one > floor and cost < W and score < 8 - LOSS
        checks = {
            "deficit_upper": deficit,
            "original_work": W,
            "uniform_disconnected_floor": floor,
            "disconnected_at_common_threshold": lo**2,
            "margin": lo**2 - W,
        }
        print(
            name,
            {k: float(v) for k, v in checks.items()},
            "one block",
            float(one),
            "control",
            float(cost),
            float(score),
        )
        data = read("contrast_floor/readings.json")
        for key in (
            "release",
            "level1_manifest_sha256",
            "sphere_sha256",
            "wasm_sha256",
        ):
            assert data[key] == src[key]
        assert (
            data["closing_sha256"]
            == sha256((BASE / "uniform_release/word.json").read_bytes()).hexdigest()
        )
        assert F(data["common_score_threshold"]) == 8 - LOSS
        receipt = data[name]
        assert receipt["directed_edges"] == len(adj)
        assert all(F(receipt[k]["value"]) == v for k, v in checks.items())
        assert F(receipt["rival"]["score_upper"]["value"]) == score
        assert F(receipt["rival"]["work"]["value"]) == cost


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    audit(p.parse_args().archive)
