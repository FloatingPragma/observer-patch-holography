"""Two minimax comparisons on the full induced seven-owner graph."""

from functools import lru_cache
from itertools import combinations
import heapq
from . import gates

NODES = (10, 11, 13, 33, 35, 36, 74)
LINKS = ((10, 11), (10, 13), (13, 33), (33, 35), (33, 74), (10, 36), (36, 74))
LOCAL = [tuple(NODES.index(i) for i in x) for x in LINKS]
SCHEMES = [
    t
    for k in range(1, 4)
    for t in combinations(range(7), k)
    if len(set(sum((LOCAL[i] for i in t), ()))) == 2 * k
]
SOURCE = (-3, 1, 0, 0, 0, 1, 0)
TARGET = (0, 0, 0, -3, 1, 0, 1)
PHI = {10: 1, 33: -1}
FINAL = tuple(PHI.get(i, 0) - PHI.get(j, 0) for i, j in LINKS)
ZERO = (0,) * 7


@lru_cache(None)
def moves(q):
    out = []
    for plan in SCHEMES:
        p = list(q)
        delta = [0] * 7
        for k in plan:
            i, j = LOCAL[k]
            p[i], p[j] = p[j], p[i]
            delta[k] = p[i] - p[j]
            if delta[k] == 0:
                break
        else:
            out.append((plan, tuple(p), delta))
    return out


def minimum(price, relax=False, serial=False):
    todo = [(0, 0, SOURCE, ZERO, ())]
    seen = set()
    while todo:
        h, length, z, f, path = heapq.heappop(todo)
        if (z, f) in seen:
            continue
        seen.add((z, f))
        if z == TARGET and (relax or f == FINAL):
            return h, path
        for k, y, dlt in moves(z):
            if serial and len(k) > 1:
                continue
            ff = ZERO if relax else tuple(a + b for a, b in zip(f, dlt, strict=True))
            if (y, ff) in seen:
                continue
            w = price(y, ff)
            heapq.heappush(todo, (max(h, w), length + 1, y, ff, path + (k,)))
    raise AssertionError("unreachable")


def prices(m, q):
    v = [sum(int(m.exact[i, j]) * s for j, s in q.items()) for i in m.graph]
    phase = [v[i] - v[j] for i, j in LINKS]

    def raw(_, f):
        return sum((a * m.den + 2 * b) * a for a, b in zip(f, phase, strict=True))

    @lru_cache(None)
    def grad(y, _):
        dv = [a - b for a, b in zip(y, SOURCE, strict=True)]
        return sum(
            x
            * (
                2 * v[i]
                + sum(int(m.exact[i, j]) * t for j, t in zip(NODES, dv, strict=True))
            )
            for i, x in zip(NODES, dv, strict=True)
        )

    assert raw(TARGET, FINAL) == grad(TARGET, ZERO) == 0
    return raw, grad


def direct(path):
    x = {10: 5, 11: 1, 36: 2}
    f = [0] * 7
    result = []
    for (t,) in path:
        i, j = LINKS[t]
        f[t] = gates.cross(x, i, j, f[t])
        result.append(tuple(f))
    assert x[33] == 5 and {x[35], x[74]} == {1, 2} and tuple(f) == FINAL
    return result
