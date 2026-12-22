"""Integer certificates of extreme mean on directed cycles, including loops."""

from fractions import Fraction
import numpy as np


def graph(rows):
    homes = sorted({x for r in rows for x in (r[2][0], r[2][-1])})
    index = {x: i for i, x in enumerate(homes)}
    p = np.array([index[r[2][0]] for r in rows], dtype=np.int64)
    q = np.array([index[r[2][-1]] for r in rows], dtype=np.int64)
    return p, q, len(homes)


def candidate(p, q, n, w):
    """Karp's candidate. Floating selection is separately verified."""
    if not n:
        return None
    d = np.full((n + 1, n), -np.inf)
    d[0] = 0
    for k in range(n):
        np.maximum.at(d[k + 1], q, d[k, p] + w)
        if not np.isfinite(d[k + 1]).any():
            return None
    cols = np.flatnonzero(np.isfinite(d[n]))
    avg = (d[n, cols] - d[:n, cols]) / np.arange(n, 0, -1)[:, None]
    idx = avg.argmin(0)
    j = avg[idx, np.arange(len(cols))].argmax()
    node = cols[j]
    k = idx[j]
    return Fraction(int(d[n, node] - d[k, node]), int(n - k))


def certificate(rows, weights, small=False):
    """Return a tight cycle. Check the matching potential on EVERY edge."""
    p, q, n = graph(rows)
    sign = -1 if small else 1
    w = np.asarray(weights, dtype=np.int64) * sign
    if w.shape != p.shape or (n and n**2 * 4 * int(abs(w).max()) >= 2**60):
        raise ValueError("unsafe weights")
    m = candidate(p, q, n, w)
    if m is None:
        # Kahn's test, repeated sink removal.
        nodes = set(range(n))
        for _ in range(n):
            nodes = {int(a) for a, b in zip(p, q, strict=True) if b in nodes}
            if not nodes:
                break
        if nodes:
            raise ArithmeticError("missed cycle")
        return None
    cost = w * m.denominator - m.numerator
    y = np.zeros(n, dtype=np.int64)
    for _ in range(n):
        before = y.copy()
        np.maximum.at(y, q, before[p] + cost)
        if np.array_equal(before, y):
            break
    gap = y[q] - y[p] - cost
    if (gap < 0).any():
        raise ArithmeticError("infeasible potential")
    edges = np.flatnonzero(gap == 0).tolist()
    for _ in range(n):
        first = {p[i] for i in edges}
        keep = [i for i in edges if q[i] in first]
        if len(keep) == len(edges):
            break
        edges = keep
    if not edges:
        raise ArithmeticError("no tight cycle")
    by = {p[i]: i for i in reversed(edges)}
    point = min(by)
    pos = {}
    cycle = []
    while point not in pos:
        pos[point] = len(cycle)
        u = by[point]
        cycle.append(u)
        point = q[u]
    cycle = cycle[pos[point] :]
    if Fraction(sum(int(w[i]) for i in cycle), len(cycle)) != m:
        raise ArithmeticError("wrong mean")
    return cycle, sign * m, y
