"""Recover a closed surface of contacts, then complete transmissions from tree measurements."""

from math import prod
from collections import deque
import numpy as np
from .byte_reader import P, inv


def cycles(adj):
    # The least numbered vertex fixes the starting point. Keep one direction.
    def visit(path):
        for v in adj[path[-1]]:
            if v == path[0] and len(path) in (5, 6) and path[1] < path[-1]:
                yield path
            if len(path) < 6 and v > path[0] and v not in path:
                yield from visit(path + (v,))

    for i in range(len(adj)):
        yield from visit((i,))


def surface(mate):
    adj = (mate.reshape(-1, 3) // 3).tolist()
    n = len(adj)
    if any(len(set(row)) != 3 or i in row for i, row in enumerate(adj)):
        raise ValueError("Non-simple contacts")
    index = {(i, j): 3 * i + k for i, row in enumerate(adj) for k, j in enumerate(row)}
    rings = list(cycles(adj))
    if n - len(mate) // 2 + len(rings) != 2:
        raise ValueError("Euler test failed")
    corners = set()
    around = [[] for _ in mate]
    for f, ring in enumerate(rings):
        for k, i in enumerate(ring):
            j = ring[(k + 1) % len(ring)]
            corners.add((i, *sorted((j, ring[k - 1]))))
            a = index[i, j]
            b = index[j, i]
            if mate[a] != b:
                raise ValueError("Bad reciprocal lane")
            around[a].append((f, 1))
            around[b].append((f, -1))
    if len(corners) != 3 * n or any(len(row) != 2 for row in around):
        raise ValueError("Missing or repeated incidence")
    # Three contacts per vertex and two rings per edge force each local turn once.
    orientation = {0: 1}
    work = [0]
    while work:
        f = work.pop()
        ring = rings[f]
        for i, j in zip(ring, ring[1:] + ring[:1], strict=True):
            for g, d in around[index[i, j]]:
                if g == f:
                    continue
                required = -d * orientation[f]
                if g not in orientation:
                    work.append(g)
                    orientation[g] = required
                elif orientation[g] != required:
                    raise ValueError("Incompatible orders")
    if len(orientation) != len(rings):
        raise ValueError("Disconnected surface")
    out = []
    for f, ring in enumerate(rings):
        seq = ring[:: orientation[f]]
        out.append(
            tuple(index[i, j] for i, j in zip(seq, seq[1:] + seq[:1], strict=True))
        )
    return out


def choose(mate):
    known = []
    depth = {0: 0}
    work = deque([0])
    while work:
        h = work.popleft()
        for d in range(3 * h, 3 * h + 3):
            i = int(mate[d]) // 3
            if i not in depth:
                known.append(d)
                work.append(i)
                depth[i] = depth[h] + 1
    if len(depth) * 3 != len(mate):
        raise ValueError("Disconnected graph")
    for d, b in enumerate(mate):
        if depth[d // 3] % 2 == depth[int(b) // 3] % 2:
            return known, d
    raise ValueError("No odd comparison")


def closes(a, rings, g):
    return all(
        prod(int(a[d]) for d in ring) % P == pow(g, len(ring), P) for ring in rings
    )


def complete(mate, rings, tree_values, g):
    a = tree_values.copy()
    pending = list(rings)
    while pending:
        before = len(pending)
        again = []
        for ring in pending:
            missing = [i for i in ring if not a[i]]
            if len(missing) > 1:
                again.append(ring)
            elif missing:
                d = missing[0]
                known = prod(int(a[i]) for i in ring if i != d)
                a[d] = pow(g, len(ring), P) * inv(known) % P
                a[mate[d]] = -g * g * inv(a[d]) % P
        if before == len(again):
            raise ValueError("Insufficient independent transmissions")
        pending = again
    if not a.all() or not closes(a, rings, g) or np.any((a * a[mate] + g * g) % P):
        raise ValueError("Inconsistent completion")
    return a
