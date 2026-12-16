"""Join the two reconstructions to the actual two-contact routes of each terminal."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from ..... import dynamics
from .....openwave.row_26 import paired_screen, screen_area, screen_inputs, screen_patch


@dataclass(frozen=True)
class Survey:
    homes: tuple
    reports: np.ndarray
    labels: np.ndarray
    terminals: np.ndarray
    positions: np.ndarray
    optics: np.ndarray
    edges: np.ndarray
    count: np.ndarray
    arrival: float


def optical(data):
    first, flips, _, _, ix = paired_screen.measurements(data)
    h = paired_screen.lag(first[ix[0], 0])
    x, axis, transverse, _ = paired_screen.chart(first[:, :4], ix[:4])
    pos, _ = paired_screen.orient(x, axis, transverse, ix, flips[ix[[0, -1]]], h)
    observed, _ = paired_screen.repeat(pos, np.array(data["pairs"]))
    order = np.argsort(observed[:, :, 1], axis=1)
    scale = np.linalg.norm(pos[ix[2]]-pos[ix[0]])
    return (pos-pos[0])/scale, order


def routes(links, pairs):
    """Match by membership in the contact lists. No geometric cutoff."""
    lookup = {tuple(p): j for j, p in enumerate(pairs)}
    steps = {}
    for i in np.unique(pairs):
        target = [k for j in links[i] if j >= 0 for k in links[j] if k >= 0 and k != i]
        if len(set(target)) != len(target):
            raise ValueError("Multiple two-contact routes to one end")
        steps[i] = [i]+sorted(target)
    found = []
    for i, (a, b) in enumerate(pairs):
        for r in steps[a]:
            for s in steps[b]:
                j = lookup.get((r, s))
                if j is not None and j > i:
                    found.append((i, j, int(a != r)+int(b != s)))
    return np.array(found, dtype=int).T


def calibration(names, links, row):
    a = int(row[0])
    b = next(int(i) for i in links[a] if i >= 0 and sum(links[i] >= 0) >= 2)
    c = next(int(i) for i in links[b] if i >= 0 and i != a)
    x, y, z = map(int, names[[a, b, c]])
    process = dynamics.Sector([(x, y), (y, z)], {x: 4, y: 0, z: 0}, [0, 0])
    dist = process.distribution(2)
    p = sum(v for word, v in dist.items() if word[process.owners.index(z)] == 4)
    if abs(p-.25) > 1e-14 or abs(sum(dist.values())-1) > 1e-14:
        raise ValueError("Check neutral relay")
    return .25


def recover():
    data = screen_inputs.read()
    names, links, _ = screen_patch.read()
    pairs = np.array(data["pairs"])
    points, order = optical(data)
    labels, terminals = np.unique(pairs, return_inverse=True)
    terminals = terminals.reshape(pairs.shape)
    aligned = np.take_along_axis(terminals, order, axis=1)
    slots = np.searchsorted(names, labels)
    if (np.intersect1d(*aligned.T).size or not np.array_equal(names[slots], labels)
            or len(np.unique(aligned, axis=0)) != len(pairs)):
        raise ValueError("Unresolved charge assignment")
    # Signed route reconstruction has both transverse orientations reversed.
    sites, _ = screen_area.lattice(data)
    positions = sites*np.array([-np.sqrt(3), -1., 1.])/2
    np.testing.assert_allclose(points, positions, rtol=0, atol=1e-8)
    y = {name: v-u for name, u, v, _ in data["routes"]}
    if any(y[int(labels[a])] >= y[int(labels[b])] for a, b in aligned):
        raise ValueError("Route and optical orders disagree")
    ordered = slots[aligned]
    left, right = links[ordered[:, 0]], links[ordered[:, 1]]
    if np.any((left[:, :, None] == right[:, None, :]) & (left[:, :, None] >= 0)):
        raise ValueError("The two moves can share an intermediate")
    i, j, count = routes(links, ordered)
    arrival = calibration(names, links, ordered[0])
    return Survey(tuple(data["observers"]), np.array(data["ids"]), labels, aligned,
                  positions, points, np.column_stack((i, j)), count, arrival)


def census(data, select):
    edges = data.edges[select]
    n = len(data.reports)
    i, j = edges.T
    adjacency = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)).tocsr()
    components, labels = connected_components(adjacency, directed=False)
    degree = np.bincount(edges.ravel(), minlength=n)
    vectors = data.positions[i]-data.positions[j]
    moments = np.zeros((n, 3, 3))
    products = vectors[:, :, None]*vectors[:, None, :]
    for end in (i, j):
        np.add.at(moments, end, products)
    ranks = np.sum(np.linalg.eigvalsh(moments) > 1e-8, axis=1)
    return dict(edges=len(edges), components=components, largest=int(max(np.bincount(labels))),
                ranks=np.bincount(ranks, minlength=4).tolist(), maximum=int(degree.max()))
