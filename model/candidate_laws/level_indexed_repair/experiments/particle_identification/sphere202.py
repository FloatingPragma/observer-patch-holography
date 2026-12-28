"""Physical neighbor and finite-collar helpers for the Level 202 particle experiments."""

from collections import deque
from functools import cache
from pathlib import Path
import sys

import numpy as np

LAW = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(LAW))
sys.path.insert(0, str(LAW.parents[1] / "experiments" / "mamenas_visser_formation"))
from reader import peer
from engine import Settlement
from opening import Opening
from screen import FACES, Screen
from ports import LEAN, OPPOSITE, PORTS, RINGS

LEVEL = 202
ROOTS = Screen(0)
CONFIG = dict(
    root_neighbor=ROOTS.across.tolist(), root_reciprocal_slot=ROOTS.back.tolist()
)


@cache
def opposite_side(level, home, side):
    return peer(CONFIG, level, home, side)


@cache
def neighbours(home):
    return tuple(opposite_side(LEVEL, home, k)[0] for k in range(3))


def peers(u):
    return tuple(2 * h + 1 - u % 2 for h in neighbours(u // 2))


@cache
def rotations():
    generators = []
    for ring in RINGS:
        p = list(PORTS)
        for a, b in zip(ring, ring[1:] + ring[:1]):
            p[a], p[OPPOSITE[a]] = b, OPPOSITE[b]
        generators.append(tuple(LEAN[p[LEAN.index(i)]] for i in range(12)))
    group = {tuple(range(12))}
    todo = deque(group)
    while todo:
        g = todo.popleft()
        for r in generators:
            t = tuple(r[i] for i in g)
            if t not in group:
                group.add(t)
                todo.append(t)
    directed = {f[k:] + f[:k] for f in FACES for k in range(3)}
    assert len(group) == 60 and all(
        tuple(g[i] for i in f) in directed for g in group for f in FACES
    )
    return group


@cache
def distances(radius):
    result = {1017: 0}
    todo = deque(result)
    while todo:
        h = todo.popleft()
        if result[h] == radius:
            continue
        for v in neighbours(h):
            if v not in result:
                result[v] = result[h] + 1
                todo.append(v)
    return result


@cache
def front_opening(radius):
    """Bare neighborhood of triangle 1017 with ascending physical payer priority."""
    names = sorted({0, neighbours(0)[1], *distances(radius)})
    ids = {h: i for i, h in enumerate(names)}

    def loc(u):
        return 2 * ids[u // 2] + u % 2

    sink = 2 * len(names)
    active = np.r_[np.ones(sink, bool), False]
    assert all(h % 257 != 139 for h in names)
    near = np.full((sink + 1, 3), sink, np.int32)
    for i, h in enumerate(names):
        for k, v in enumerate(neighbours(h)):
            if v in ids:
                for lane in range(2):
                    near[2 * i + lane, k] = loc(2 * v + 1 - lane)
    priority = np.sort(near, axis=1)
    priority[priority == sink] = -1
    mesh = Opening(
        LEVEL,
        1,
        0,
        names,
        [],
        loc(2 * neighbours(0)[1] + 1),
        near,
        sink,
        active.astype(np.int32),
        np.zeros(sink + 1, np.int32),
        active,
        np.zeros(sink + 1, np.uint8),
        priority,
        None,
    )
    return mesh, loc
