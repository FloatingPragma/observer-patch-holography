"""Keep the observed seam signs while changing the outside of the field network."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from .. import read


@dataclass(frozen=True)
class Patch:
    points: frozenset
    status: dict
    gates: tuple
    faces: tuple
    darts: dict


def unfold(chart, gates):
    """Continue the directed sides of the AB triangle around all observed cycles."""
    rows = chart.rows
    anchor = gates[0][0]
    tiles = {anchor: ((0, 0), (1, 0), (0, 1))}
    pending = [anchor]
    status, darts, adjacent = {}, {}, {}
    while pending:
        owner = pending.pop()
        tri = tiles[owner]
        for s, neighbor in enumerate(rows[owner]):
            other = abs(neighbor)
            a, b, c = tri[s], tri[(s+1) % 3], tri[(s+2) % 3]
            darts[owner, other] = a
            edge = tuple(sorted((a, b)))
            if status.setdefault(edge, neighbor > 0) != (neighbor > 0):
                raise ValueError("Nonreciprocal signs")
            across = (b, a, tuple(i+j-k for i, j, k in zip(a, b, c, strict=True)))
            if adjacent.setdefault(other, frozenset(across)) != frozenset(across):
                raise ValueError("Inconsistent neighbour triangle")
            if other not in rows:
                continue
            t = rows[other].index(owner if neighbor > 0 else -owner)
            tile = across[-t:]+across[:-t]
            if other in tiles:
                if tiles[other] != tile:
                    raise ValueError("Inconsistent orientation around a cycle")
            else:
                tiles[other] = tile
                pending.append(other)
    if len(set(adjacent.values())) != len(adjacent) or len(tiles) != len(rows):
        raise ValueError("Overlapping or disconnected owner triangles")
    faces = [set() for _ in chart.area]
    for dart, i in chart.index.items():
        faces[i].add(darts[dart])
    if list(map(len, faces)) != chart.area or len(set.union(*faces)) != sum(chart.area):
        raise ValueError("Apparatus areas do not match the unfolding")
    directed = tuple((darts[g], darts[g[::-1]]) for g in gates)
    if not all(status[tuple(sorted(g))] for g in directed):
        raise ValueError("Gate is absent")
    return Patch(frozenset(darts.values()), status, directed, tuple(faces), darts)


def apparatus():
    chart, gates, _, digest = read.apparatus()
    if digest != "6236176755ea7648bbc37a6c70cabfb46d233137b1fc6bc2abf1d2976477eb7d":
        raise ValueError("Recheck signed observer rows")
    return chart, gates, unfold(chart, gates)


def groups(count, absent):
    """Project onto potentials constant across every absent seam."""
    a, b = np.asarray(absent, dtype=int).reshape(-1, 2).T
    adj = sparse.coo_matrix((np.ones(len(a)), (a, b)), shape=(count, count))
    return connected_components(adj, directed=False)[1]


def matrix(group, i, j):
    """Keep multiplicities. An edge inside one merged face cancels."""
    a, b = group[i], group[j]
    adj = sparse.coo_matrix((np.ones(len(i)), (a, b)),
                            shape=(int(group.max())+1,)*2).tocsr()
    return sparse.csgraph.laplacian(adj+adj.T).tocsr()


@dataclass(frozen=True)
class Sheet:
    lap: sparse.csr_matrix
    area: np.ndarray
    current: np.ndarray
    group: np.ndarray
    i: np.ndarray
    j: np.ndarray


def extend(patch, side, *, periodic=True, volume=False, depth=None):
    """The central layer is first. Perpendicular edges avoid the observed patch."""
    if side < 4 or (volume and not periodic):
        raise ValueError("Use finite squares or periodic boxes")
    offset = side//2

    def index(point):
        x, y = point
        if not (0 < x+offset < side-1 and 0 < y+offset < side-1):
            raise ValueError("Missing clearance to the edge of the square")
        return (x+offset)*side+y+offset

    if depth is not None and (not volume or depth < 4):
        raise ValueError("Check number of layers")
    layers = (depth or side) if volume else 1
    cells = np.arange(side*side*layers).reshape(-1, side, side)
    steps = ((1, 0), (0, 1), (1, -1))
    if periodic:
        i = np.tile(cells.ravel(), len(steps))
        j = np.concatenate([np.roll(cells, step, (1, 2)).ravel() for step in steps])
    else:
        grid = cells[0]
        i = np.r_[grid[:-1, :].ravel(), grid[:, :-1].ravel(), grid[:-1, 1:].ravel()]
        j = np.r_[grid[1:, :].ravel(), grid[:, 1:].ravel(), grid[1:, :-1].ravel()]
    if volume:
        near = np.ones_like(cells, dtype=bool)
        near.ravel()[[index(p) for p in patch.points]] = False
        above = np.roll(cells, -1, axis=0)
        use = near & near.ravel()[above]
        i, j = np.r_[i, cells[use]], np.r_[j, above[use]]
    absent = [(index(a), index(b)) for (a, b), on in patch.status.items() if not on]
    group = groups(cells.size, absent)
    mass = np.bincount(group)
    for face in patch.faces:
        ids = {group[index(p)] for p in face}
        if len(ids) != 1 or mass[ids.pop()] != len(face):
            raise ValueError("Exterior changed a known face")
    area = np.bincount(group, weights=np.bincount(np.r_[i, j])/6) if periodic else mass
    current = np.zeros((len(area), 2))
    for k, (a, b) in enumerate(patch.gates):
        current[group[index(a)], k] += 1
        current[group[index(b)], k] -= 1
    return Sheet(matrix(group, i, j), area, current, group, i, j)
