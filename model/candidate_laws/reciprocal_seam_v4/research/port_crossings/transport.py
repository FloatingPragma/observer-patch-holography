"""Make a bearing permutation from electric transfers on the original contact graph."""

from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..matched_supply import rail
from ..port_motion import ports

IDENTITY = tuple(range(12))
FLIP = np.eye(4)[[1, 0, 3, 2]]


@lru_cache(maxsize=1)
def frames():
    """Half turns about edge midpoints. Group the perpendicular axes by commutation."""
    n = ports.bearings()
    turns = set()
    for i, j in combinations(range(len(n)), 2):
        if n[i] @ n[j] <= 0:
            continue
        axis = n[i]+n[j]
        rotated = 2*np.outer(n @ axis, axis)/(axis @ axis)-n
        p = tuple(map(int, (rotated @ n.T).argmax(axis=1)))
        if np.linalg.norm(rotated-n[list(p)]) > 1e-10:
            raise ValueError("The half turn misses a bearing")
        turns.add(p)
    groups = {tuple(sorted(q for q in turns if all(p[q[i]] == q[p[i]] for i in IDENTITY)))
              for p in turns}
    if len(turns) != 15 or len(groups) != 5 or any(len(f) != 3 for f in groups):
        raise ValueError("Require five perpendicular frames")
    return tuple(sorted(groups))


def compensation():
    """A spare rail follows each near tip during routing. It releases nine square units."""
    r = rail.certify(1)
    paid = r["prices"][1]-r["prices"][0]
    return np.array([0, 9+paid, 0, 9+paid])/PHASE_DENOMINATOR


def contact(u, *, paid=True):
    """Two counts on crossed seats followed by the two within-port flips."""
    if abs(abs(u)-1) > 1e-10:
        raise ValueError("Require one charged link")
    w = compensation() if paid else np.array([0, 9, 0, 9])/PHASE_DENOMINATOR
    exchange = np.zeros((4, 4), complex)
    exchange[2:, :2] = u*np.eye(2)[::-1]
    exchange[:2, 2:] = exchange[2:, :2].conj().T
    h = np.diag(w)+RATE*(np.eye(4)-exchange)
    return FLIP @ expm(-2j*h)


@lru_cache(maxsize=15)
def walks(p):
    """Root at a moved edge. Grow one path to each orbit of the half turn."""
    if not any(p in f for f in frames()):
        raise ValueError("Require a spatial half turn")
    n = ports.bearings()
    edges = (n @ n.T > 0) & ~np.eye(len(n), dtype=bool)
    root = next(j for j, k in enumerate(p) if edges[j, k])
    paths = [(root,)]
    used = {root, p[root]}
    for path in paths:
        for i in np.flatnonzero(edges[path[-1]]):
            if i not in used:
                paths.append((*path, int(i)))
                used.update((i, p[i]))
    if len(used) != 12:
        raise ValueError("Disconnected orbit graph")
    return tuple(x[::-1]+tuple(p[j] for j in x) for x in paths)


def schedule(p):
    """Swap endpoints. Undo the prefix to put every interior address back."""
    for path in walks(p):
        words = list(zip(path[:-1], path[1:], strict=True))
        yield from words
        yield from reversed(words[:-1])


def turns(links, *, paid=True):
    """Compile all spatial turns. Only the shifts on actual neighbouring contacts act."""
    result = {IDENTITY: np.eye(24, dtype=complex)}
    hardware = {}
    for frame in frames():
        for p in frame:
            u = result[IDENTITY].copy()
            for j, k in schedule(p):
                if (j, k) not in hardware:
                    hardware[j, k] = contact(links[k, j], paid=paid)
                ids = [j, j+12, k, k+12]
                u[ids] = hardware[j, k] @ u[ids]
            result[p] = u
    return result


def facing(j):
    """A half turn carrying bearing zero to j. Choose before reading the price."""
    if j == 0:
        return IDENTITY
    return next(p for f in frames() for p in f if p[0] == j)
