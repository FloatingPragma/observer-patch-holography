"""Optional regeneration of paired_score.json.gz. Requires NumPy and SciPy."""

from fractions import Fraction as Q
from gzip import compress
from heapq import heapify, heappop, heappush
from itertools import product
from json import dumps
from math import lcm, prod
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from paired_score import (
    ALL,
    CAPACITY,
    J,
    TABLES,
    XS,
    YS,
    award,
    check,
    compatible,
    unobserved,
)


def sparse_solution(matrix, rhs):
    """Rational elimination on a proposed independent support."""
    cols = [set() for _ in range(matrix.shape[1])]
    rows = []
    for i in range(len(rhs)):
        sl = slice(matrix.indptr[i], matrix.indptr[i + 1])
        row = {j: Q(int(v)) for j, v in zip(matrix.indices[sl], matrix.data[sl]) if v}
        rows.append(row)
        for j in row:
            cols[j].add(i)
    queue = [(len(row), i) for i, row in enumerate(rows) if row]
    heapify(queue)
    b = [Q(int(x)) for x in rhs]
    pivots = []
    while queue:
        size, i = heappop(queue)
        if len(rows[i]) != size:
            continue
        row, rows[i] = rows[i], {}
        j = min(row, key=lambda k: len(cols[k]))
        for k in row:
            cols[k].discard(i)
        pivot = row.pop(j)
        row = {k: v / pivot for k, v in row.items()}
        value = b[i] / pivot
        pivots.append((j, row, value))
        for other in cols[j]:
            out = rows[other]
            factor = out.pop(j)
            for k, v in row.items():
                if k not in out:
                    cols[k].add(other)
                w = out.get(k, 0) - factor * v
                if w:
                    out[k] = w
                else:
                    del out[k]
                    cols[k].remove(other)
            b[other] -= value * factor
            if out:
                heappush(queue, (len(out), other))
            else:
                assert b[other] == 0
    assert len(pivots) == len(cols)
    x = [Q(0)] * len(cols)
    for j, row, value in reversed(pivots):
        x[j] = value - sum(v * x[k] for k, v in row.items())
    return x


def constraints():
    ids, scores, moments, orders = [], [], [], []
    for z in sorted(ALL, key=lambda z: not any(z)):
        tables = compatible(z)
        ids.extend(tables)
        for i in tables:
            t = TABLES[i]
            scores.append(award(z, *(t[2 * h + j] for h, j in enumerate(J))))
        if not any(z):
            break
        block = [[1] * len(tables)]
        for slots in unobserved(z):
            block.append([prod(TABLES[i][j] for j in slots) for i in tables])
        moments.append(sparse.csr_matrix(block))
        orders.extend([3 - z.count(0)] + [0] * (len(block) - 1))
    caps = sparse.coo_matrix(
        (np.ones(len(ids)), (ids, np.arange(len(ids)))), shape=(len(TABLES), len(ids))
    )
    zeros = sparse.csr_matrix((len(orders), len(TABLES)))
    mat = sparse.vstack(
        (caps, sparse.hstack((sparse.block_diag(moments), zeros))), format="csr"
    )
    # At equality only maximizing outputs on each hidden table are needed.
    best = np.zeros(len(TABLES))
    np.maximum.at(best, ids, scores)
    keep = np.flatnonzero(best[ids] == scores)
    return mat[:, keep], keep, orders


def generate():
    mat, keep, orders = constraints()
    for x, y in product(XS, YS):
        w = (5056 - 6 * x - 16 * y) / 24
        d = lcm(x.denominator, y.denominator, w.denominator)
        targets = [0, int(d * x), int(d * y), int(d * w)]
        rhs = [d * c for c in CAPACITY] + [targets[i] for i in orders]
        proposal = linprog(np.zeros(len(keep)), A_eq=mat, b_eq=rhs)
        assert proposal.success, proposal.message
        support = np.flatnonzero(proposal.x > 1e-7)
        sol = sparse_solution(mat[:, support], rhs)
        scale = lcm(*(q.denominator for q in sol))
        mass = [0] * 2646
        for i, value in zip(keep[support], sol, strict=True):
            if i < len(mass):
                mass[i] = int(value * scale)
        row = [scale * d, *mass]
        check(x, y, row)
        yield row


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    path = Path(sys.argv[1])
    if path.exists():
        raise FileExistsError(path)
    records = list(generate())
    with path.open("xb") as out:
        out.write(compress(dumps(records, separators=(",", ":")).encode(), mtime=0))
