"""Dual upper bounds on a first moment for arbitrary 3D positions. No meter data."""

from math import isqrt
from itertools import product

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from ...unison_loom import balance, moment_map, reader
from ..causal_clock import records

UNIT = 10**6
EXTRA = 10**4
V = 120250
CHOICES = ("all", "swaps", "directed")


def ledger(info):
    m = reader.layout(info)
    tab = records.words(info, m)
    D = balance.design(info)[0].astype(int)
    J = tab[:, :, 2] - tab[:, :, 0]
    Q = J.cumsum(axis=0) @ D.T
    U = moment_map.bearings(info)
    # Integer axes for a reproducible bound independent of LP tolerances.
    W = np.rint(UNIT * (Q @ U)).astype(np.int64)
    A = (Q.T @ W) * 2 - Q[-1, :, None] * W[-1]
    return m, tab, D, Q, U, W, A


def inequalities(m, tab, kind):
    """Each entry (edges, send, receive) bounds summed lengths by v + epoch_receive - epoch_send."""
    i, j = m.pair.T
    odd = (tab[:, :, 0] != tab[:, :, 2]) & ((tab[:, :, 0] + tab[:, :, 1]) % 2 == 1)
    if kind == "directed":
        out = []
        for e in range(len(i)):
            if np.any(odd[:, e] & (tab[:, e, 0] != 1)):
                out.append(((e,), int(i[e]), int(j[e])))
            if np.any(odd[:, e] & (tab[:, e, 1] != 1)):
                out.append(((e,), int(j[e]), int(i[e])))
        return out
    if kind not in ("all", "swaps"):
        raise ValueError(kind)
    out = []
    for h in range(m.n):
        incident = np.flatnonzero((i == h) | (j == h))
        if kind == "all":
            out.append((tuple(incident), None, None))
            continue
        sets = {tuple(incident[row]) for row in odd[:, incident]}
        for s in sorted(sets):
            if s and not any(set(s) < set(r) for r in sets):
                out.append((s, None, None))
    return out


def upper_norm(row):
    return isqrt(sum(int(t) ** 2 for t in row) - 1) + 1 if any(row) else 0


def bound(A, pair, rows, proof):
    """Verify with integers. The flow and timing weights can come from any source."""
    if len(proof["flow"]) != len(pair):
        raise ValueError("wrong edge count")
    n = len(A)
    balance = [[int(x) * EXTRA for x in v] for v in A]
    need = [0] * len(pair)
    offset = [0] * n
    for e, vec in enumerate(proof["flow"]):
        if len(vec) != 3 or any(type(t) is not int for t in vec):
            raise ValueError("flow")
        i, j = pair[e]
        for k in range(3):
            balance[i][k] -= vec[k]
            balance[j][k] += vec[k]
        need[e] = upper_norm(vec)
    budget = 0
    for idx, c in proof["price"]:
        if c <= 0 or type(c) is not int or not 0 <= idx < len(rows):
            raise ValueError("price")
        budget += c
        edges, i, j = rows[idx]
        for e in edges:
            need[e] -= c
        if i is not None:
            offset[j] += c
            offset[i] -= c
    # Uncovered edge costs at most two radii. A bounded solution for the
    # origin inequalities exists by taking shortest paths from a new root.
    residual = sum(map(upper_norm, balance)) + 2 * sum(max(0, v) for v in need)
    residual += (
        2
        * n
        * max(1, max((len(es) for es, i, j in rows if i is not None), default=1))
        * sum(map(abs, offset))
    )
    return dict(
        intercept=residual,
        slope=budget,
        scale=UNIT * EXTRA,
        numerator=UNIT * residual + V * budget,
    )


def solve(A, pair, rows):
    """Generate flow suggestions via a polyhedral outer approximation of the Euclidean ball."""
    n, m = len(A), len(pair)
    unit = np.array([v for v in product([-1, 0, 1], repeat=3) if any(v)], float)
    unit /= np.linalg.norm(unit, axis=1)[:, None]
    # The linear relaxation uses |u.x| <= 1 and |u.(x_i-x_j)| <= length.
    i, j = pair.T
    B = sparse.coo_matrix(
        (np.tile([1.0, -1.0], m), (np.repeat(np.arange(m), 2), pair.ravel())),
        shape=(m, n),
    )
    U = sparse.csr_matrix(unit)
    length = sparse.kron(sparse.eye(m), -np.ones((len(unit), 1)))
    meters = sparse.lil_matrix((len(rows), m))
    offsets = sparse.lil_matrix((len(rows), n))
    for k, (edges, s, t) in enumerate(rows):
        meters[k, list(edges)] = 1
        if s is not None:
            offsets[k, s], offsets[k, t] = 1, -1
    mat = sparse.bmat(
        [
            [sparse.kron(sparse.eye(n), U), None, None],
            [sparse.kron(B, U), length, None],
            [None, meters, offsets],
        ],
        format="csr",
    )
    rhs = np.repeat([1.0, 0.0, V / UNIT], [n * len(unit), m * len(unit), len(rows)])
    # Scale only for the LP. The separate checker recalculates the bound.
    scale = max(abs(A).max(), 1)
    cost = np.r_[-A.ravel() / scale, np.zeros(m + n)]
    result = linprog(cost, A_ub=mat, b_ub=rhs, bounds=(None, None), method="highs-ipm")
    if not result.success:
        raise ArithmeticError(result.message)
    y = np.maximum(0.0, -result.ineqlin.marginals) * scale * EXTRA
    F = y[n * len(unit) : (n + m) * len(unit)].reshape(m, -1) @ unit
    prices = np.rint(y[(n + m) * len(unit) :]).astype(np.int64)
    proof = dict(
        flow=np.rint(F).astype(np.int64).tolist(),
        price=[[int(k), int(prices[k])] for k in np.flatnonzero(prices)],
    )
    return dict(proof=proof, check=bound(A, pair, rows, proof))


def build(info):
    m, tab, D, Q, U, W, A = ledger(info)
    return {k: solve(A, m.pair, inequalities(m, tab, k)) for k in CHOICES}


if __name__ == "__main__":
    import json
    from pathlib import Path
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("where", type=Path)
    args = parser.parse_args()
    args.where.mkdir(exist_ok=False, parents=True)
    for key, info, *_ in records.receipts():
        data = build(info)
        (args.where / (key + ".json")).write_text(
            json.dumps(data, separators=(",", ":")) + "\n"
        )
        print(
            key,
            [
                (k, round(v["check"]["numerator"] / (UNIT**2 * EXTRA), 3))
                for k, v in data.items()
            ],
            flush=True,
        )
