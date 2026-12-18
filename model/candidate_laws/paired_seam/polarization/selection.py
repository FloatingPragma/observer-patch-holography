"""Bounds against every profile and every occupation, including coherent mixtures."""

from collections import Counter
from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from ..reader import Band
from .law import LABELS, Law


@dataclass(frozen=True)
class Transport:
    homes: int
    smallest: float
    largest: float
    norm_squared: float


def transport_bounds(t):
    if (t.shape[0] != t.shape[1] or not t.shape[0] or t.shape[0] % 2 or
            not np.isfinite(t.data).all() or (t - t.getH()).nnz):
        raise ValueError("Expected finite Hermitian spin transport")
    square = t @ t
    diagonal = square.diagonal().real
    return Transport(t.shape[0] // 2, float(diagonal.min()), float(diagonal.max()),
                     float(abs(square).sum(axis=1).max()))


def margins(info, law, r):
    """Worst energy increase per home of a given magnitude relative to uniform r."""
    if r not in LABELS or r < 0:
        raise ValueError("Invalid trial magnitude")
    blocks = law.blocks().values()
    if not r:
        # The change of the negative band sum is at most half the trace norm
        # of the change in the one-particle matrix.
        linear = 2 * sum(g * copies for g, copies in blocks)
        return {q: law.cost * q*q - linear * q for q in LABELS if q > 0}
    v = info.largest
    lo = hi = 0.
    costs = {q: 0. for q in LABELS if q >= 0 and q != r}
    for strength, copies in blocks:
        if not strength:
            continue
        mass = strength * r
        lo += copies * strength**2 / sqrt(v + mass**2)
        hi += copies * strength / r
        for q in costs:
            difference = sqrt(v + (strength*q)**2) - sqrt(v + mass**2)
            costs[q] += copies * difference**2 / sqrt(info.norm_squared + mass**2)
    for q in costs:
        costs[q] += (q*q - r*r) * (law.cost - (lo if q < r else hi))
    return costs


def check_cuts(g):
    """Each edge belongs to two simple cycles meeting only on that edge."""
    n = g["n"]
    i, j = g["ei"], g["ej"]
    graph = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    if connected_components(graph, directed=False, return_labels=False) != 1:
        raise ValueError("Disconnected carrier")
    edges = Counter(tuple(sorted((int(x), int(y)))) for x, y in zip(i, j, strict=True))
    if any(v != 1 or a == b for (a, b), v in edges.items()):
        raise ValueError("Need simple contacts")
    uses = {e: [] for e in edges}
    for index, loop in enumerate(g["corner_loops"]):
        if len(set(loop)) != len(loop) or len(loop) < 3:
            raise ValueError("Need simple cycles")
        for a, b in zip(loop, list(loop[1:]) + [loop[0]], strict=True):
            edge = tuple(sorted((int(a), int(b))))
            if edge not in uses:
                raise ValueError("Unknown cycle contact")
            uses[edge].append(index)
    if any(len(pair) != 2 for pair in uses.values()) or len(set(map(tuple, uses.values()))) != len(uses):
        raise ValueError("Inadequate cycle cover")


@dataclass(frozen=True)
class Result:
    magnitude: int
    margins: dict[int, float]
    other_profiles: float
    added: dict[str, Band]
    isolated: dict[str, bool]


def competing(info, law, r, m, strength=0.):
    """Cost floor outside the selected sectors, also for one number change."""
    # Competing profiles are constant, contain a zero, change sign without
    # zeros, or have a single sign and at least two nonzero magnitudes.
    constant = info.homes * min(m.values())
    wall = 3 * law.contact
    with_zero = wall + (m[0] if r else min(m.values()))
    mixed_sign = 4 * wall
    single_sign = wall + min(cost for q, cost in m.items() if q)
    return min(constant, with_zero, mixed_sign, single_sign + strength)


def select(g, t, law=Law()):
    """Bound the ground and the cost of changing one block number by one."""
    info = transport_bounds(t)
    if info.homes != g["n"]:
        raise ValueError("Different numbers of homes")
    check_cuts(g)
    trials = [(r, margins(info, law, r)) for r in LABELS if r >= 0]
    proved = [(r, m) for r, m in trials if min(m.values()) > 1e-8]
    if len(proved) != 1:
        raise ValueError("Magnitude unresolved by the local bounds")
    r, m = proved[0]
    other = competing(info, law, r, m)
    if other <= 1e-8:
        raise ValueError("Competing sign patterns unresolved")
    intervals, isolated = {}, {}
    for name, (strength, _) in law.blocks().items():
        upper = sqrt((strength*r)**2 + info.smallest)
        competitor = competing(info, law, r, m, strength)
        intervals[name] = Band(min(competitor, strength*r), upper)
        isolated[name] = bool(competitor > upper + 1e-8)
    return Result(r, m, other, intervals, isolated)
