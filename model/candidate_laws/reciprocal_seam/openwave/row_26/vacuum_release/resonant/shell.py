"""Which of the 90 exchanges can stay in the same longitudinal energy?"""

from fractions import Fraction as Q
from math import prod

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

from .....electric import CHARGE_THIRDS, swap_term
from ....row_27.pentagon_light.atlas import require
from ....row_27.phase_source.measure import reflect
from ..composite.sample import spoke

RING = (0, 256, 512, 768, 1024)
SCALE = 2**46


def sources():
    """Index left/right words by 2j and 2j+1 in clockwise hole order."""
    for j in range(5):
        for k in (2, 3):
            colours = iter((1, 2, 3))
            yield {
                a: 5 if i == (j + k) % 5 else next(colours)
                for i, a in enumerate(RING)
                if i != j
            }


def rotate(s):
    """The image of an oriented pentagon determines the whole dual triangulation."""
    rim = s.full.curl[0]
    side = {}
    for e in rim:
        a, b = s.full.seams[e]
        side[frozenset((a, b))] = next(f for f, _ in s.full.sides[e] if f != 0)
    edge = [side[frozenset((a, b))] for a, b in zip(RING, RING[1:] + RING[:1])]
    perm = {0: 0, **dict(zip(edge, edge[1:] + edge[:1]))}
    adj = [(edge[i - 1], edge[i]) for i in range(5)]
    while adj:
        a, b = adj.pop()
        x, y = perm[a], perm[b]
        both = set(s.dual[a]) & set(s.dual[b])
        fresh = both - perm.keys()
        if fresh:
            (c,) = fresh
            (u,) = (set(s.dual[x]) & set(s.dual[y])) - {
                perm[v] for v in both if v in perm
            }
            perm[c] = u
            adj.extend([(a, c), (b, c)])
    require(set(perm.values()) == set(s.dual), "Missing face")
    owners = {frozenset(f): int(a) for a, f in s.faces.items()}
    new = {int(a): owners[frozenset(perm[i] for i in f)] for a, f in s.faces.items()}
    require(all(new[b] in s.g[new[a]] for a, b in s.full.seams), "Not a rotation")
    require(tuple(new[j] for j in RING) == RING[1:] + RING[:1], "Changed rim")
    # The reflection fixes 0, swaps 256/1024 and hence 512/768.
    symmetry = reflect(s, spoke(s.g, 0))
    require(symmetry["swaps"] == [1, 0, 5, 4, 3, 2], "Changed reflection")


def charge(word):
    return tuple(sorted((a, CHARGE_THIRDS[x]) for a, x in word.items() if x))


def moves(s, word):
    edges = sorted({tuple(sorted((a, int(b)))) for a in word for b in s.g[a]})
    require(len(edges) == 9, "Unexpected occupied contacts")
    for a, b in edges:
        t = swap_term(word.get(a, 0), word.get(b, 0))
        new = word.copy()
        new[a], new[b] = t.left, t.right
        yield (a, b), t.flux, charge(new)


def certificate(s):
    """Rounded potential and exact residual for every allowed first transfer."""
    rotate(s)
    poles = [x for x in s.dual if s.dual.degree(x) == 5]
    cover = max(
        nx.multi_source_dijkstra_path_length(s.dual, poles, weight=None).values()
    )
    across = max(
        max(nx.single_source_shortest_path_length(s.dual, x)[y] for y in poles)
        for x in poles
    )
    require(len(s.dual) == 2562 and across + 2 * cover <= 72, "Long path")
    require(Q(4, 2562 * 72 * 9) > Q(15, 10000) ** 2, "Mode separation")
    a, b = np.array(s.full.seams).T
    A = csr_matrix((np.ones(len(a), dtype=np.int64), (a, b)), shape=(len(s.g),) * 2)
    L = -A - A.T
    L.setdiag(3)
    words = list(sources())
    charges = list(map(charge, words))
    seen = {}
    rows = []
    for i, w in enumerate(words):
        for e, q, new in moves(s, w):
            seen.setdefault(new, len(seen))
            rows.append((i, e, q, new))
    rhs = np.zeros((len(s.g), len(seen)), dtype=np.int64)
    for key, j in seen.items():
        for v, y in key:
            rhs[v, j] = y
    raw = splu(L[1:, 1:].tocsc().astype(float)).solve(rhs[1:].astype(float))
    require(np.max(np.abs(raw)) < 32, "Integer safety")
    z = np.zeros_like(rhs)
    z[1:] = np.rint(SCALE * raw).astype(np.int64)
    residual = SCALE * rhs - L @ z
    require(np.max(np.abs(residual)) < 100, "Potential error")
    # Each charge vector is the sum of three unit transfers over
    # at most two address steps. Use the actual paths for exits too.
    err = 9 * np.sum(abs(residual), axis=0)
    costs = np.sum(z * rhs, axis=0)
    out = []
    for i, e, q, new in rows:
        u, v = seen[charges[i]], seen[new]
        delta = int(costs[v] - costs[u])
        rad = int(err[u] + err[v])
        if new in charges:
            j = charges.index(new)
            require(abs(delta) <= rad and (j == i or (i - j) % 10 in (1, 9)), "Shell")
        else:
            j = None
            require(
                1000 * (delta - rad) > 154 * SCALE and delta + rad < 3 * SCALE,
                "Another resonant branch",
            )
        out.append(dict(start=i, edge=e, write=q, end=j, difference=delta, error=rad))
    return dict(
        scale=SCALE,
        covering_radius=cover,
        pole_range=across,
        energy=int(costs[seen[charges[0]]]),
        error=int(err[seen[charges[0]]]),
        moves=out,
    )


def bound(n=2**32):
    """Operator bounds at one field step per exchange exposure t/n."""
    theta = Q(5, 4) * 16 * Q(2, 5) / 108
    tail = theta**6 / prod(6 - Q(21, 20) * k for k in range(6))
    require(tail < Q(1, 50000) ** 2, "Radiation tail")

    def error(t):
        return t * Q(6, 50000) + t / n * ((2 + 57 * t) * 4320 + 171 * t)

    return error
