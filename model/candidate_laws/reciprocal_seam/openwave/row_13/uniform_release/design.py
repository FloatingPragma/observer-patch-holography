"""Optional proposal generator. The receipt checks the integer answer independently."""

import json
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from fpylll import GSO, LLL, IntegerMatrix

from ..weak_partner_binding.measure import Calendar, enrollment
from .measure import END, columns, opening_tree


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
    k = 1000000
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


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    g = enrollment(args.archive)
    c = Calendar(g, args.archive)
    tree = opening_tree(g)
    post = columns(g, tree, END)
    alg = words(c)
    ans = np.stack([alg(x) for x in post], axis=1)
    args.output.write_text(json.dumps({"addresses": END, "post": ans.tolist()}) + "\n")
