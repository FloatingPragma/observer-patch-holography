"""Optional search with fpylll 0.6.4. Redirect stdout to compare a new proposal."""

import json
import numpy as np
from ..common_motion import move as d


def propose():
    from fpylll import GSO, LLL, BKZ, IntegerMatrix

    _, g = d.support.source()
    c = d.chart(g, False)
    a = c.area.astype(float)
    tree = d.source.opening_tree(g)
    sites = sorted(set(d.source.END) | {13, 33, 34, 35, 73, 74, 75, 79, 8})
    fields = d.source.columns(g, tree, sites)
    k, t, dl = 8000000, 7, 0.99
    C = c.C.astype(float)
    f = 1 / a
    # R on face potential
    S = 2 * np.eye(27) - f[:, None] * (C.T @ C) / 9
    v = np.eye(27)
    cols = [v[:, :26]]
    vp = v.copy()
    for i in range(1, t):
        w = S if i == 1 else S @ v - vp * (2 if i == 2 else 1)
        vp, v = v, w
        cols.append(v[:, :26])
    M0 = np.hstack(cols)
    M = (M0 - M0[-1, :])[:-1]

    inverse = np.linalg.pinv(C)
    aim = fields @ inverse.T
    aim = (aim - aim[:, [-1]])[:, :26]
    # Cholesky for impulse cost through pre-transfer slots
    A = np.zeros((26 * t, 105))
    B = np.zeros((26 * t, 27))
    G = np.zeros((26 * t, 26 * t))
    for i in range(t - 1, 0, -1):
        A[26 * i : 26 * i + 26] += C[:, :-1].T
        proj = A @ C / 6
        G += A @ A.T + (B * a) @ B.T - proj @ B.T - B @ proj.T
        B -= (A @ C) / a / 3
        A += (B @ C.T) / 3
    G += np.kron(np.eye(t), C[:, :-1].T @ C[:, :-1]) * 0.03
    T = np.linalg.cholesky(G)
    scale = 10**4
    orig = np.column_stack(
        (
            np.rint(k * scale * M.T).astype(int),
            np.rint(T * scale).astype(int),
            np.eye(M.shape[1], dtype=int),
        )
    )
    basis = IntegerMatrix.from_matrix(orig.tolist())
    r = json.load(open(d.HERE / "result.json"))
    pairs = []
    args = []
    for k0 in ("neutral", "positive"):
        for case in ("together", "apart"):
            v = r[k0]
            xy = list(zip(v["start"], v[case]["end"]))
            pairs.extend(xy)
            args.extend([aim[sites.index(j)] - aim[sites.index(i)] for i, j in xy])
    aim = np.array(args)
    sites = pairs
    LLL.reduction(basis, delta=dl)
    BKZ.reduction(basis, BKZ.Param(block_size=13, max_loops=3))
    gs = GSO.Mat(basis, update=True)

    def solve(x):
        y = np.append(-k * scale * x, np.zeros(2 * M.shape[1]))
        z = np.zeros(M.shape[1], int)
        for i in range(4):
            v = gs.babai(
                tuple(y - np.concatenate((k * scale * (M @ z), scale * (z @ T), z)))
            )
            z += np.array(basis.multiply_left(v)[26 + M.shape[1] :], int)
        return z

    Z = np.vstack([solve(x) for x in aim])
    rows = np.array(
        [
            [basis[i, j] for j in range(26 + M.shape[1], 26 + 2 * M.shape[1])]
            for i in range(M.shape[1])
        ]
    )

    def finish(Z):
        U = np.column_stack((k * M.T, T))
        R = rows @ U
        D = np.column_stack((k * aim, np.zeros((len(Z), len(T))))) + Z @ U
        for _ in range(220):
            norm = np.sum(R * R, axis=1)
            benefit = 2 * D @ R.T
            best = norm - np.abs(benefit)
            if best.min() >= -1e-8:
                break
            idx = best.argmin(axis=1)
            s = np.sign(benefit[np.arange(len(Z)), idx]) * (best.min(axis=1) < -1e-8)
            D -= R[idx] * s[:, None]
            Z -= rows[idx] * s[:, None].astype(int)
        return Z

    Z = finish(Z)
    Z = np.pad(Z.reshape(len(sites), t, 26), ((0, 0), (0, 0), (0, 1))).transpose(
        1, 0, 2
    )
    return dict(sites=sites, post=Z.tolist())


if __name__ == "__main__":
    print(json.dumps(propose()), end="")
