"""Exact obstruction for a finite periodic record and a contracted five-slot reader."""

from math import log, log10, pi, sqrt

import networkx as nx
import numpy as np
from scipy.sparse.linalg import spsolve

from ....sphere import KAPPA
from ...shell import require


def harmonic(g):
    """A nonconstant null vector of the face Laplacian over the field of seven elements."""
    pivots = {}
    for i in sorted(g):
        row = dict.fromkeys(g[i], 6)
        row[i] = g.degree(i)
        while row:
            j = max(row)
            if j not in pivots:
                inv = pow(row[j], -1, 7)
                pivots[j] = {u: k * inv % 7 for u, k in row.items()}
                break
            f = row[j]
            for u, k in pivots[j].items():
                r = (row.get(u, 0) - k * f) % 7
                if r:
                    row[u] = r
                else:
                    row.pop(u, None)
    h = np.zeros(len(g), int)
    h[0] = 1
    for j in sorted(pivots):
        h[j] = -sum(h[u] * k for u, k in pivots[j].items()) % 7
    return h


def certificate(s, v, W):
    g = s.dual
    L = (v.c.T @ v.c).tocsr()
    h = harmonic(g)
    require(not np.any((L @ h) % 7), "Alias witness")
    diff = (v.c @ h) % 7
    for u, w in [(0, 1024), (512, 768)]:
        require(diff[s.full.index[u, w]] != 0, "Invisible witness")
    # At equality lambda = 9 the three values sum to zero on each owner.
    same = nx.Graph()
    for a, b in g.edges:
        same.add_edge(*sorted(set(g[a]) & set(g[b])))
    require(set(same) == set(g) and nx.is_connected(same), "Saturated mode")
    R = L.tocsc().multiply(1 / (9 * v.a)).tocsr()
    H = (R - R @ R).tocsr()
    # A wrapped field from the alias family itself. Use radian units.
    y = 2 * pi * ((L @ h) // 7)
    require(max(abs(y)) > pi and abs(y.sum()) < 1e-8, "Empty control")
    z = y.copy()
    m = 0
    while max(abs(z)) >= pi:
        z = H @ z
        m += 1
    # Numerically invert the principal angles on their certified branch.
    b = np.angle(np.exp(1j * z))
    for _ in range(m):
        b = np.r_[0, spsolve(H[1:, 1:], b[1:])]
        b -= v.a * (b.sum() / v.a.sum())
    require(max(abs(b - y)) < 1e-6, "Recovery failed")
    # Five-slot stencil on the actual flux recurrence, including nonzero velocity.
    x0, x1 = y, W[:, 0]
    slots = [x0, x1]
    for _ in range(3):
        slots.append(2 * slots[-1] - slots[-2] - R @ slots[-1])
    measured = np.array([-1, 3, -4, 3, -1]) @ np.stack(slots)
    require(max(abs(measured - H @ slots[2])) < 1e-10, "Stencil")
    var = sqrt(12) / (2 * KAPPA)

    def log_bound(q, r):
        return int(
            np.ceil(log10(2 * len(g)) - pi * pi * 16**r / (2 * var * q * q * log(10)))
        )

    return dict(
        mod7="".join(map(str, h)),
        filter_depth=m,
        max_alias=round(float(max(abs(y)) / (2 * pi))),
        tail_log10_ceiling={
            str(q): [log_bound(q, r) for r in range(3)] for q in (1, 4)
        },
    )
