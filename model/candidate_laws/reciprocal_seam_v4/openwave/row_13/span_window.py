"""An all-input lower bound on free terminal span, including late windows."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from . import open_tail as source

OUT = Path(__file__).with_suffix(".json")
MASKS = [frozenset(x) for x in combinations(range(12), 3)]
INDEX = {w: i for i, w in enumerate(MASKS)}
N = len(MASKS)
CASES = (
    (10, [1, 6], 8900),
    (10, [1, 2, 3, 5, 6], 16300),
    (11, [0, 1, 3, 5, 7, 9, 11], 2290),
    (11, [1, 5, 9, 13], 58),
)


def system(layers, stops, span):
    """Nonnegative masses. E p = (0,...,0,1) and G p ≤ 0 at each gate."""
    steps, reads = [], []
    for t in range(min(stops), max(stops) + 1):
        if t in stops:
            reads.append(len(steps))
        if t < max(stops):
            steps.extend(layers[t % len(layers)])
    cost = np.zeros((len(steps) + 1, N), dtype=np.int64)
    for j, mask in enumerate(MASKS):
        occupied = set(range(12)) - mask
        if max(occupied) - min(occupied) + 1 > span:
            cost[reads, j] = 1

    eq, ineq = [], []
    for t, k in enumerate(steps):
        for j, mask in enumerate(MASKS):
            a = t * N + j
            if (k in mask) == (k + 1 in mask):
                eq.append([(a, 1), (a + N, -1)])
            elif k in mask:
                b = t * N + INDEX[mask ^ {k, k + 1}]
                eq.append([(a, 1), (b, 1), (a + N, -1), (b + N, -1)])
                # Any one input and one output carry at least 2/7 of the pair.
                for u, v in ((a, b), (b, a)):
                    for z in (a + N, b + N):
                        ineq.append([(u, -5), (v, 2), (z, -7)])
    eq.append([(j, 1) for j in range(N)])

    def matrix(rows):
        i, j, v = np.array([(i, j, v) for i, row in enumerate(rows) for j, v in row]).T
        return coo_matrix((v, (i, j)), shape=(len(rows), cost.size)).tocsr()

    return cost, matrix(eq), matrix(ineq)


def certify(layers, stops, span, micros):
    """Use the optimizer only for a proposal. Check the rounded dual over integers."""
    cost, e, g = system(layers, stops, span)
    b = np.zeros(e.shape[0])
    b[-1] = 1
    proposal = linprog(cost.ravel(), g, np.zeros(g.shape[0]), e, b, method="highs-ds")
    assert proposal.success
    scale = 2**40
    y = np.rint(proposal.eqlin.marginals * scale).astype(np.int64)
    w = np.rint(proposal.ineqlin.marginals * scale).astype(np.int64)
    assert (w <= 0).all()
    assert max(abs(int(q)) for q in (min(y), max(y), min(w), max(w))) < 2**46
    assert int(abs(e).sum(axis=0).max()) + int(abs(g).sum(axis=0).max()) < 64
    defect = (scale * cost.ravel() - e.T @ y - g.T @ w).reshape(cost.shape)
    # Every time slice has mass one. Sum signed minima as unbounded integers.
    lower = int(y[-1]) + sum(map(int, defect.min(axis=1)))
    assert 10**6 * lower > micros * scale * len(stops)
    return dict(exceed=span, stops=stops, floor_per_million=micros)


def read():
    raw = source.OUT.read_bytes()
    old = json.loads(raw)
    chart = source.m.route(12, False)
    assert all(old[k] == chart[k] for k in chart)
    return dict(
        **chart,
        companion=old["companion"],
        manifest=old["manifest"],
        open_tail_sha256=sha256(raw).hexdigest(),
        masks=N,
        windows=[certify(chart["layers"], stops, span, f) for span, stops, f in CASES],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
