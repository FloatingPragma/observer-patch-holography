"""Geometric predictions from the declared layout. No time series or run keys."""

from itertools import combinations

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ....unison.round_screen import geometry
from ....unison_loom import reader

RHO = 0.995
STEP = 1.26


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def bearings(info):
    """Normalized bisectors, also at the second subdivision."""
    triangles = np.asarray(info["faces"])
    layout = geometry.chart(triangles)
    n = layout.xyz.copy()
    while len(triangles) > 20:
        parent = triangles.reshape(-1, 4, 3)[:, :3, 0]
        sides = np.array(
            sorted({p for f in parent for p in combinations(sorted(f), 2)})
        )
        start = len(parent) // 2 + 2
        # Ascending parent-side order is part of the supplied address system.
        n[start : start + len(sides)] = unit(n[sides].sum(axis=1))
        triangles = parent
    return layout.edges, n


def contact_bins(v, edges):
    b = v[:, edges].min(axis=2)
    np.fill_diagonal(b, 0)
    return b


def bins(theta, level, rho=RHO, speed=STEP):
    distance = 2 * np.arcsin(rho * np.sin(theta / 2))
    return 1 + np.ceil(distance / (speed / 2**level)).astype(int)


def maps(info):
    m = reader.layout(info)
    edges, n = bearings(info)
    for side, (a, b) in zip(edges, m.pair, strict=True):
        if set(side) != set(info["faces"][a]).intersection(info["faces"][b]):
            raise ValueError("contact mismatch")
    # Compare with a separately constructed incidence prediction.
    incident = np.zeros((len(n), len(edges)), bool)
    for corners, ids, _ in m.rings:
        incident[corners[:, None], ids] = True
    if not np.array_equal(np.nonzero(incident.T)[1].reshape(-1, 2), edges):
        raise ValueError("ring mismatch")
    d = shortest_path(incident.T @ incident, directed=False, unweighted=True).astype(
        int
    )
    ring = np.stack([d[:, row].min(axis=1) + 1 for row in incident], axis=1)
    theta = np.arccos(np.clip(n @ n.T, -1, 1))
    np.fill_diagonal(theta, 0)
    angle = theta[edges].min(axis=1)
    lev = info["level"]
    v = bins(angle, lev)
    return dict(
        angle=angle,
        edges=edges,
        vertex=v,
        seam=contact_bins(v, edges),
        ring=ring,
        graph=d,
        surface=bins(angle, lev, 1.0),
        faster=bins(angle, lev, speed=STEP * 1.25),
    )


def point_angles(info):
    """First angular band of the home contact matrix."""
    nbr = np.asarray(info["neighbors"])
    adj = np.zeros((len(nbr), len(nbr)))
    adj[np.arange(len(nbr))[:, None], nbr] = 1
    _, vectors = np.linalg.eigh(adj)
    centers = unit(vectors[:, -4:-1])
    bearings = unit(centers[reader.layout(info).pair].sum(axis=1))
    theta = np.arccos(np.clip(bearings @ bearings.T, -1, 1))
    np.fill_diagonal(theta, 0)
    return theta
