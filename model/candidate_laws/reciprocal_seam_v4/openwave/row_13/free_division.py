"""Can a certain division survive after the separator has been removed?"""

from fractions import Fraction as R
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import finite_threshold as f

OUT = Path(__file__).with_suffix(".json")


def masks(layouts):
    hole = np.argmax(layouts == 0, axis=1)
    rank = ((layouts == 1) & (np.arange(10) < hole[:, None])).sum(1)
    return [np.repeat((hole > 0) & (hole < 9) & (rank == k), 5) for k in (0, 3, 6)]


def loss(gates, visits, shift):
    """Lower bound on lost weight for every normalized coherent input."""
    x = gates[0].toarray()
    for j in range(1, visits):
        x = gates[j % 4] @ x
    d = x.conj().T @ x
    del x
    assert abs(d - d.conj().T).max() < 1e-12
    d *= -12
    d[np.diag_indices(len(d))] += 12
    return f.certify(d, shift) / 12


def witness(g, gates, cols, side):
    # Specify the exact layout one visit after release. The inverse is supplied.
    target = [1, 1, 1, 4, 0, 5 if side == "N" else 4, 5, 1, 1, 1]
    chosen = np.all(g.data[0] == target, axis=1)
    assert sum(chosen) == 1
    x = gates[0].conj().T @ np.kron(chosen, g.det)
    gap = np.logical_or.reduce(masks(g.data[0]))
    triple = cols[:, :360]
    out = []
    for j in range(6):
        failure = np.linalg.norm(x[~gap]) ** 2
        assert abs(np.linalg.norm(triple.T @ x) ** 2 + failure - 1) < 1e-12
        out.append(round(f.UNIT * failure))
        if j < 5:
            x = gates[j % 4] @ x
    return dict(after_A=target, misses=out)


def run():
    raw = f.OUT.read_bytes()
    chart = f.cuts.s.wiring(False)
    assert all(json.loads(raw)[k] == v for k, v in chart.items())
    out = dict(**chart, finite_threshold_sha256=sha256(raw).hexdigest(), unit=f.UNIT)
    for side in "NP":
        g, cols = f.panel(side)
        gates = [g.layer(row) for row in f.LAYERS]
        groups = masks(g.data[0])
        assert [sum(map(int, m)) for m in groups] == [540, 1800, 540]
        gaps = []
        for mask in groups:
            others = np.logical_or.reduce(groups) & ~mask
            assert all(u[others][:, mask].nnz == 0 for u in gates)
            gaps.append(str(loss([u[mask][:, mask] for u in gates], 5, 47)))
        split = [(cols.T @ (u @ cols)).tocsr() for u in gates]
        broad = loss(split, 16, 4)
        assert min(map(R, gaps)) > R(3, 50) and broad > R(17, 3750)
        out[side] = dict(
            gap_loss_by_rank=gaps,
            division_loss=str(broad),
            control=witness(g, gates, cols, side),
        )
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
