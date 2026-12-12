"""Optional approximation of a delayed transverse field by integer circulations.
The proof in score.py checks only the proposed integer lists.
"""

import json

import numpy as np
from fpylll import GSO, LLL, IntegerMatrix

from .arms import HERE, SCALE, controls


def propose():
    (E, B, C, corners), _ = controls()
    a = corners / 6
    e = C[:, :-1].astype(float)
    b = np.zeros((len(a), e.shape[1]))
    blocks = []
    for _ in range(11):
        blocks.append(np.vstack((e, b)))
        e = e - C @ b / 3
        b = b + (C.T @ e) / a[:, None] / 3
    M = np.hstack(blocks)
    k = 1000000
    basis = IntegerMatrix.from_matrix(
        np.column_stack(
            (np.rint(k * M.T).astype(int), np.eye(M.shape[1], dtype=int))
        ).tolist()
    )
    LLL.reduction(basis, delta=0.98)
    gs = GSO.Mat(basis, update=True)
    out = []
    for v in np.column_stack([E, B]):
        y = np.append(k * v / SCALE, np.zeros(M.shape[1]))
        d = np.zeros(M.shape[1], dtype=int)
        for _ in range(5):
            move = gs.babai(tuple(y - np.append(k * (M @ d), d)))
            d += np.array(basis.multiply_left(move)[M.shape[0] :], int)
        out.append(d.reshape(11, 26).tolist())
    return out


if __name__ == "__main__":
    pulses = propose()
    with (HERE / "loops.json").open("x") as f:
        f.write(
            "[\n"
            + ",\n".join(json.dumps(a, separators=(",", ":")) for a in pulses)
            + "\n]\n"
        )
