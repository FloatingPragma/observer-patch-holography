"""Bounds from directed contact counts, independent of every initial hand."""

from collections import deque
from functools import cache
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from opening import prepare


@cache
def physical():
    chart = run_path(str(HERE.parent / "energy/recoil/sphere.py"))
    assert chart["LEVEL"] == 202
    assert sorted(h % 257 for h in chart["PROTECTED"]) == [0, 0, 3, 60, 61, 188, 197]
    return chart


def neighbours(station):
    chart = physical()
    return tuple(-1 if chart["drain"](v // 2) else v for v in chart["chart"](station))


def collar(contacts, centre, radius=None):
    """Use -1 for a true collector. Count cuts to outside workers separately."""
    queue = deque([(centre, 0)])
    index = {centre: 0}
    rows = []
    while queue:
        u, depth = queue.popleft()
        row = contacts(u)
        assert len(row) == 3 and index[u] == len(rows)
        rows.append(row)
        if depth == radius:
            continue
        for v in row:
            if v >= 0 and v not in index:
                index[v] = len(index)
                queue.append((v, depth + 1))
    n = len(index)
    links = np.array([[index.get(v, n) for v in row] for row in rows])
    outside = np.array([sum(v >= 0 and v not in index for v in row) for row in rows])
    return links, outside, list(index)


SCALE = 10**12


def enclose(links, outside, issue_cap=0, *, surplus=None):
    """Propose a pair of weights, then prove the two inequalities on integers."""
    n = len(links)
    if surplus is None:
        surplus = np.full(n, 3, dtype=np.int64)
    assert surplus.shape == (n,) and surplus.dtype.kind == "i"
    assert 0 <= surplus.min() <= surplus.max() <= 3
    assert not outside.any() or issue_cap > 0
    i, j = np.where(links < n)
    graph = sparse.csc_matrix((np.ones(len(i)), (i, links[i, j])), shape=(n, n))
    assert (graph != graph.T).nnz == 0
    rhs = np.ones((n, 2))
    rhs[:, 0] = 0
    rhs[0, 0] = 1
    green, guard = spsolve(3 * sparse.eye(n, format="csc") - graph, rhs).T
    target = np.zeros(n, dtype=np.int64)
    target[0] = SCALE
    bounds = []
    for sign in (-1, 1):
        proposal = np.maximum(0, green * SCALE + sign * 6 * guard)
        assert np.isfinite(proposal).all() and proposal.max() < 10**16
        weights = np.rint(proposal).astype(np.int64)
        values = np.append(weights, 0)[links]
        total = values.sum(axis=1)
        assert (sign * (3 * weights - total - target) >= 0).all()
        # All component products fit in int64. Accumulate in Python integers.
        error = np.abs(3 * values - total[:, None]).max(axis=1)
        limit = 3 * sum(map(int, weights * surplus)) + sign * sum(map(int, error))
        if sign == 1:
            edge = sum(map(int, weights * outside))
            limit += 3 * ((issue_cap + 2) // 3) * edge
        bounds.append(sign * ((sign * limit) // SCALE) - int(surplus[0]))
    assert 0 <= bounds[0] <= bounds[1]
    return tuple(bounds)


def complete(centre, radius=192):
    assert not physical()["drain"](centre // 2)
    cap = run_path(str(HERE / "capacity.py"))["CAP"][0]
    links, outside, _ = collar(neighbours, centre, radius)
    return enclose(links, outside, issue_cap=15 * cap)


def opening_bounds(a):
    def contacts(u):
        return tuple(int(v) if v != a.sink else -1 for v in a.near[u])

    def bounds(u):
        links, outside, sites = collar(contacts, u)
        return enclose(links, outside, surplus=a.stock[sites] - 1)
    receivers = [2 * a.names.index(h) for h in (0, 138)]
    assert all(a.active[u] for u in receivers)
    return tuple(bounds(u) for u in receivers)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for level in (2, 3, 4, 5, 202):
        print(level, opening_bounds(prepare(level)))
    print("Physical Level 202", complete(0), complete(276))
