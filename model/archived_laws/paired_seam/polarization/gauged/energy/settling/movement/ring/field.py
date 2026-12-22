"""Construct electric preparations satisfying Gauss with one common receiver B."""

from collections import deque
from dataclasses import dataclass

import numpy as np

from .....law import prices
from ...routes import geometry
from ..preparation import pentagon


@dataclass(frozen=True)
class Boundary:
    ring: tuple[int, ...]
    receiver: int
    paths: tuple
    outward: np.ndarray
    field: np.ndarray
    charge: int

    def links(self, counts):
        """Counts are the five active occupations. The last link labels circulation."""
        delta = (counts-1)*self.charge
        offset = -np.cumsum(delta+self.outward, axis=1)
        if np.any(offset[:, -1] % 13):
            raise ValueError("Uncompensated charge")
        electric = (offset[:, None, :]+np.arange(13)[None, :, None]) % 13
        balance = np.roll(electric, 1, axis=2)-electric-self.outward
        if np.any((balance-delta[:, None, :]) % 13):
            raise ArithmeticError("Inconsistent electric reading")
        return electric


def route(net, start, end, forbidden):
    """Shortest continuation leaving the first two layers untouched."""
    paths = deque([(start,)])
    visited = set(forbidden)
    visited.add(start)
    while paths:
        path = paths.popleft()
        if path[-1] == end:
            return path
        for v in sorted(map(int, net.neighbours[path[-1]])):
            if v not in visited:
                visited.add(v)
                paths.append((*path, v))
    raise ValueError("Disconnected exterior")


def boundary(net, charge, spread):
    ring = pentagon(net)
    (direct, _), _ = geometry(net)
    b = direct[-1]
    outside = []
    for j, x in enumerate(ring):
        neighbours = set(map(int, net.neighbours[x]))
        if neighbours.intersection(ring) != {ring[j-1], ring[(j+1) % 5]}:
            raise ValueError("The face must have no chord")
        y, = neighbours.difference(ring)
        outside.append(y)
    if len(set(outside)) != 5 or b in (*ring, *outside):
        raise ValueError("The receiver must be at least two links away")
    outgoing = np.zeros(5, dtype=int)
    paths = []
    flow = np.zeros_like(net.neighbours, dtype=int)
    for k, (x, y) in enumerate(zip(ring, outside, strict=True)):
        if not spread and x != direct[0]:
            continue
        residue = (8*charge) % 13 if spread else charge
        z = b if x == direct[0] else min(int(j) for j in net.neighbours[y] if j not in ring)
        if z in outside:
            raise ValueError("The first two links must leave the face")
        path = (x, y, *route(net, z, b, (*ring, *outside)))
        paths.append(path)
        outgoing[k] = residue
        for u, v in zip(path[:-1], path[1:], strict=True):
            flow[u, tuple(net.neighbours[u]).index(v)] += residue
            flow[v, tuple(net.neighbours[v]).index(u)] -= residue
    divergence = flow.sum(axis=1)
    divergence[b] += charge
    divergence[list(ring)] -= outgoing
    if np.any(divergence % 13):
        raise ArithmeticError("Wrong exterior source")
    site = prices()[flow % 13].sum(axis=1)/2
    total = site+site[net.neighbours].mean(axis=1)
    return Boundary(ring, b, tuple(paths), outgoing, total[list(ring)], charge)
