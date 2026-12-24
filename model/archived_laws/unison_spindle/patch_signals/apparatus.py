"""Two fixed sets of readings. The graph gives addresses, with no length calibration."""

from functools import lru_cache
from typing import NamedTuple

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import sphere
from ...unison_loom import reader


class Patch(NamedTuple):
    home: int
    corners: np.ndarray
    internal: np.ndarray
    prefix: tuple
    origins: np.ndarray


@lru_cache(maxsize=1)
def apparatus():
    faces = sphere.sphere(2)
    # The clock needs incidence and port orientation only. A fixed legal
    # order keeps the bookings' ballots out of both local readers.
    peers = [sorted(row) for row in sphere.adjacency(faces.tolist())]
    grid = reader.layout(dict(level=2, faces=faces.tolist(), partners=peers))
    edge = np.array([sorted(set(faces[i]) & set(faces[j])) for i, j in grid.pair])
    graph = np.zeros((grid.corners, grid.corners))
    graph[edge[:, 0], edge[:, 1]] = 1
    distances = shortest_path(graph, directed=False, unweighted=True, indices=[0, 3])
    if distances[0, 3] != 12:
        raise ValueError('wrong separation')
    patches = []
    for home, centre, d in zip((0, 160), (0, 3), distances, strict=True):
        corners = np.flatnonzero(d <= 2)
        internal = np.flatnonzero(d[edge].max(axis=1) <= 2)
        # One shell per remaining update for the latest possible mark.
        radius = d[edge].min(axis=1)
        prefix = tuple(np.flatnonzero(radius <= k) for k in (5, 4, 3))
        origins = np.flatnonzero(d[faces].min(axis=1) <= 5)
        if (centre not in faces[home] or (len(corners), len(internal)) != (16, 35)
                or not np.isin(grid.pair[prefix[0]], origins).all()):
            raise ValueError('wrong patch')
        patches.append(Patch(home, corners, internal, prefix, origins))
    if np.intersect1d(patches[0].origins, patches[1].origins).size:
        raise ValueError('shared clock input')
    return grid, tuple(patches)


def layout(info):
    if info['level'] != 2 or not np.array_equal(info['faces'], sphere.sphere(2)):
        raise ValueError('require the Level 2 chart')
    grid = reader.layout(info)
    np.testing.assert_array_equal(grid.pair, apparatus()[0].pair)
    return grid
