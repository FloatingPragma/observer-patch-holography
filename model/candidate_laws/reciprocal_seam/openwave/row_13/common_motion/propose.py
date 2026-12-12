"""Optional integer proposal only. The final replay uses no lattice package."""

import json
from pathlib import Path
from ..uniform_release import design as d
from ..unconditional_breakup.measure import ARCHIVE
import numpy as np
from fpylll import GSO, LLL, IntegerMatrix


def words(c):
    # At comparison t the desired initial displacement is pulled back by t.
    # A nearest lattice vector cancels all transverse components simultaneously.
    a = c.area.astype(float)
    e = c.C[:, :-1].astype(float)
    b = np.zeros((len(a), e.shape[1]))
    columns_t = []
    for _ in range(11):
        columns_t.append(np.vstack((e, b)))
        e = e - c.C @ b / 3
        b = b + (c.C.T @ e) / a[:, None] / 3
    M = np.hstack(columns_t)
    k = 100000000
    lattice = np.column_stack(
        (np.rint(k * M.T).astype(int), np.eye(M.shape[1], dtype=int))
    )
    basis = IntegerMatrix.from_matrix(lattice.tolist())
    LLL.reduction(basis, delta=0.98)
    g = GSO.Mat(basis, update=True)
    transverse = c.C @ np.linalg.pinv(c.C)

    def approximate(x):
        y = np.concatenate([-k * (transverse @ x), np.zeros(len(a) + M.shape[1])])
        d = np.zeros(M.shape[1], dtype=int)
        for _ in range(5):
            v = g.babai(tuple(y - np.append(k * (M @ d), d)))
            d += np.array(basis.multiply_left(v)[M.shape[0] :], int)
        return np.pad(d.reshape(11, 26), ((0, 0), (0, 1)))

    return approximate


def run():
    g = d.enrollment(ARCHIVE)
    c = d.Calendar(g, ARCHIVE)
    tree = d.opening_tree(g)
    sites = sorted(set(d.END) | {13, 33, 34, 35, 73, 74, 75, 79, 8})
    print(sites, flush=True)
    alg = words(c)
    print("Reduced", flush=True)
    post = d.np.stack([alg(x) for x in d.columns(g, tree, sites)], axis=1)
    Path(__file__).with_name("drives.json").write_text(
        json.dumps({"sites": sites, "post": post.tolist()}, separators=(",", ":"))
        + "\n"
    )


if __name__ == "__main__":
    run()
