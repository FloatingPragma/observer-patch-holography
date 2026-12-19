"""Exact maximum directed cycle mean with a separate integer certificate check."""

from graphlib import CycleError, TopologicalSorter
from math import gcd
from numbers import Integral

import numpy as np


def _integer(v):
    if not isinstance(v, Integral) or isinstance(v, bool):
        raise ValueError("integer required")
    return int(v)


def _inputs(n, i, j, cost):
    n = _integer(n)
    if not 1 <= n <= 1920:
        raise ValueError("invalid graph size")
    i, j, w = map(np.asarray, (i, j, cost))
    if not i.size or i.shape != j.shape or i.shape != w.shape:
        raise ValueError("nonempty parallel vectors required")
    for a, limit in ((i, n - 1), (j, n - 1), (w, 3_200_000)):
        if a.ndim != 1 or a.dtype.kind not in "iu" or a.min() < 0 or a.max() > limit:
            raise ValueError("invalid edge vector")
    i, j, w = (a.astype(np.int64, copy=False) for a in (i, j, w))
    keys = n * i + j
    if (i == j).any() or (keys[:-1] >= keys[1:]).any():
        raise ValueError("need unique sorted edges between distinct vertices")
    return n, i, j, w


def check(n, i, j, cost, cert):
    """Raise ValueError unless an actual cycle attains a global upper bound.

    Sum the edge bounds around any competing cycle. Its potential terms
    telescope, bounding its mean by this witness. Use Python integers even
    for a certificate supplied with a very large arbitrary origin.
    """
    n, i, j, w = _inputs(n, i, j, cost)
    try:
        cycle = list(map(_integer, cert["cycle"]))
        total = _integer(cert["total"])
        p = list(map(_integer, cert["potential"]))
    except (TypeError, KeyError) as exc:
        raise ValueError("invalid certificate") from exc
    length = len(cycle)
    if len(p) != n or not 2 <= length <= n or min(cycle) < 0 or max(cycle) >= len(w):
        raise ValueError("invalid certificate size or index")
    if len(set(i[cycle])) != length or any(
        j[a] != i[b] for a, b in zip(cycle, cycle[1:] + cycle[:1])
    ):
        raise ValueError("edges do not form a simple directed cycle")
    if total != sum(int(w[k]) for k in cycle):
        raise ValueError("wrong total")
    for a, b, c in zip(i.tolist(), j.tolist(), w.tolist(), strict=True):
        if length * c > total + p[b] - p[a]:
            raise ValueError("potential fails an edge inequality")
    return True


def _tight_cycle(i, j, tight):
    """The attained cycle uses only tight edges. Keep original edge indices."""
    graph = TopologicalSorter()
    lookup = {}
    for e in np.flatnonzero(tight).tolist():
        a, b = int(i[e]), int(j[e])
        graph.add(b, a)
        lookup[a, b] = e
    try:
        graph.prepare()
    except CycleError as exc:
        path = exc.args[1]
        return [lookup[a, b] for a, b in zip(path, path[1:])]
    raise ValueError("no cycle attaining the bound")


def solve(n, i, j, cost):
    """Karp's formula on the reversed graph, allowing every start vertex.

    D[k,u] is the maximum weight of a k-edge walk starting at u in the
    original graph. All lengths through n fit in int64. An unreachable
    entry stays negative after n additions and cannot outrank any walk.
    """
    n, i, j, w = _inputs(n, i, j, cost)
    starts = np.flatnonzero(np.r_[True, i[1:] != i[:-1]])
    origins = i[starts]
    D = np.full((n + 1, n), -(10**10), dtype=np.int64)
    D[0] = 0
    for k in range(n):
        D[k + 1, origins] = np.maximum.reduceat(w + D[k, j], starts)
    if D[n].max() < 0:
        raise ValueError("no directed cycle")

    # Max over vertices of the min of (D[n,u]-D[k,u])/(n-k).
    # Every finite n-walk has all shorter prefixes. Missing n-walks get
    # a negative minimum at k=0. Distinct ratios with denominators <= n
    # differ by at least 1/n². Scaling and flooring thus preserves order.
    # Even with the missing sentinel absolute products stay below 7e16.
    key = (D[n] - D[:n]) * (n * n)
    key //= np.arange(n, 0, -1)[:, None]
    u = int(key.min(axis=0).argmax())
    k = int(key[:, u].argmin())
    a, b = int(D[n, u] - D[k, u]), n - k
    common = gcd(a, b)
    a, b = a // common, b // common

    # With mean a/b removed, cycles have nonpositive weight. The best
    # remaining reward from each vertex is attained within n-1 steps.
    D[:n] *= b
    D[:n] -= np.arange(n)[:, None] * a
    p = -D[:n].max(axis=0)
    cycle = _tight_cycle(i, j, b * w == a + p[j] - p[i])
    scale, remainder = divmod(len(cycle), b)
    if remainder:
        raise ValueError("cycle length incompatible with reduced mean")
    cert = dict(cycle=cycle, total=a * scale, potential=(p * scale).tolist())
    check(n, i, j, w, cert)
    return cert
