"""Exact dipole responses on a finite measured aperture."""

from fractions import Fraction as F
from itertools import combinations

import networkx as nx
import sympy as sp


def require(ok, name):
    if not ok:
        raise ValueError(name)


def resistance(graph, terminals, boundary=()):
    """Short the specified boundary, eliminate unused vertices and certify by witnesses.

    The witnesses on the original graph also check the direction of both
    inequalities. Unit conductance on each enrolled seam.
    """
    require(nx.is_connected(graph) and len(terminals) == len(set(terminals)), "survey")
    boundary = set(boundary)
    vertex = {v: (-1 if v in boundary else v) for v in graph}
    adj = {v: {} for v in vertex.values()}

    def add(a, b, gain):
        if a != b:
            adj[a][b] = adj[b][a] = adj[a].get(b, F()) + gain

    for x, y in graph.edges():
        add(vertex[x], vertex[y], F(1))
    keep = list(dict.fromkeys(vertex[v] for v in terminals))
    if boundary and -1 not in keep:
        keep.append(-1)
    pending = set(adj) - set(keep)
    history = []
    while pending:
        a = min(pending, key=lambda x: (len(adj[x]), x))
        pending.remove(a)
        row = adj.pop(a)
        total = sum(row.values())
        history.append((a, row, total))
        for i in row:
            adj[i].pop(a)
        for i, j in combinations(row, 2):
            add(i, j, row[i] * row[j] / total)
    # Ground the last retained vertex. Unit-current experiments have
    # zero total injection, so the choice of this reference cancels.
    L = sp.Matrix(
        [
            [sum(adj[i].values()) if i == j else -adj[i].get(j, 0) for j in keep[:-1]]
            for i in keep[:-1]
        ]
    )
    G = L.inv(method="DM")
    cols = {}
    for u in keep:
        phi = {
            v: F(G[k, keep.index(u)]) if u != keep[-1] else F()
            for k, v in enumerate(keep[:-1])
        }
        phi[keep[-1]] = F()
        for a, row, total in reversed(history):
            phi[a] = sum(gain * phi[i] for i, gain in row.items()) / total
        # Verify every recovered basis current on the uneliminated edges.
        flow = dict.fromkeys(phi, F())
        for x, y in graph.edges():
            i, j = vertex[x], vertex[y]
            z = phi[i] - phi[j]
            flow[i] += z
            flow[j] -= z
        require(
            all(z == int(t == u) - int(t == keep[-1]) for t, z in flow.items()),
            "Kirchhoff",
        )
        cols[u] = phi
    out = {}
    for x, y in combinations(terminals, 2):
        i, j = vertex[x], vertex[y]
        r = cols[i][i] - cols[i][j] - cols[j][i] + cols[j][j]
        require(r >= 0 and cols[i][j] == cols[j][i], "reciprocity")
        out[x, y] = r
    return out
