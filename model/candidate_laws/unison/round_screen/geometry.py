"""A supplied round metric derived from the incidence of the received triangles.

The subdivision fixes integer barycentric labels. We choose a regular parent
icosahedron, radial projection and a radius preserving the nominal area of the
flat mesh. None of those metric choices is an observer's range measurement.
"""

from dataclasses import dataclass
from math import isqrt, pi, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra


@dataclass(frozen=True)
class Chart:
    edges: np.ndarray  # lexicographic, smaller corner first
    area: np.ndarray  # per vertex, in units of sqrt(3)/2
    weight: np.ndarray  # per edge, unit weight on the unit equilateral mesh
    radius: float
    xyz: np.ndarray  # unit vectors for comparisons, in an arbitrary frame
    opposite: np.ndarray  # antipodal corner index


def _labels(t, edges, n):
    """Twelve bounded floods on corner contacts identify the original faces."""
    degree = np.bincount(edges.ravel())
    roots = np.flatnonzero(degree == 5)
    if len(roots) != 12 or not np.isin(degree, [5, 6]).all():
        raise ValueError("expected twelve degree-five corners and otherwise six")
    graph = coo_matrix((np.ones(len(edges)), edges.T), shape=(len(degree),) * 2).tocsr()
    dist = dijkstra(graph, directed=False, indices=roots, unweighted=True, limit=n)
    # Within an original face the distance to corner i is n minus its
    # barycentric numerator. Each edge changes that numerator by at most one,
    # and walking towards i attains the lower bound. Outside its star the
    # distance is at least n. Thus unreachable entries in a bounded flood are 0.
    p = np.maximum(n - dist.T, 0).astype(np.int64)
    if not np.all(p.sum(axis=1) == n) or len(np.unique(p, axis=0)) != len(p):
        raise ValueError("invalid barycentric subdivision")
    a, b = edges.T
    if not np.all(np.sum((p[a] - p[b]) ** 2, axis=1) == 2):
        raise ValueError("edge is not a single barycentric step")
    adjacent = dist[:, roots] == n
    active = p[t].sum(axis=1) > 0
    if not np.all(active.sum(axis=1) == 3) or not np.all(
        np.sum((active.astype(int) @ adjacent) * active, axis=1) == 6
    ):
        raise ValueError("triangle crosses a parent face")
    return p, adjacent


def _frame(p, adjacent):
    """Build comparison directions and antipodes after fixing all local weights."""
    # Every non-neighbor is either two steps away or the unique antipode.
    hops = np.where(adjacent, 1, np.where(adjacent @ adjacent, 2, 3))
    np.fill_diagonal(hops, 0)
    if not np.array_equal(
        np.sort(hops, axis=1), np.tile([0] + [1] * 5 + [2] * 5 + [3], (12, 1))
    ):
        raise ValueError("invalid parent distances")
    c = 1 / sqrt(5)
    gram = np.array([1, c, -c, -1])[hops]
    # Three adjacent labels choose a frame. A relabeling can rotate or
    # reflect the resulting vectors, without changing their inner products.
    a = np.flatnonzero(adjacent[0])[0]
    b = np.flatnonzero(adjacent[0] & adjacent[a])[0]
    tri = [0, a, b]
    base = np.linalg.cholesky(gram[np.ix_(tri, tri)])
    axes = np.linalg.solve(base, gram[tri]).T
    if np.max(np.abs(axes @ axes.T - gram)) > 1e-12:
        raise ValueError("parent is not icosahedral")
    xyz = p @ axes
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    index = {tuple(row): j for j, row in enumerate(p)}
    reverse = np.argmax(hops, axis=1)
    opposite = np.array([index[tuple(row)] for row in p[:, reverse]])
    return xyz, opposite


def chart(faces) -> Chart:
    """Assemble the chordal, lumped linear-element operator from corner IDs.

    The one-time label exchange extends n steps. Given those labels the
    contribution of a triangle to its three corners and edges is strictly local.
    No field values, simulator positions or fitted spectral data enter.
    """
    t = np.asarray(faces)
    if t.ndim != 2 or t.shape[1] != 3 or t.dtype.kind not in "iu":
        raise ValueError("expected integer corner triples")
    n = isqrt(len(t) // 20)
    if not n or len(t) != 20 * n**2 or t.min() != 0 or t.max() != 10 * n**2 + 1:
        raise ValueError("expected a subdivided icosahedron with consecutive IDs")
    t = t.astype(np.int64, copy=False)
    pairs = np.stack((t, np.roll(t, -1, axis=1)), axis=-1).reshape(-1, 2)
    edges, slots, counts = np.unique(
        np.sort(pairs, axis=1), axis=0, return_inverse=True, return_counts=True
    )
    if np.any(counts != 2) or np.any(edges[:, 0] == edges[:, 1]):
        raise ValueError("each proper edge must have two incident triangles")
    p, adjacent = _labels(t, edges, n)
    radius = sqrt(len(t) * sqrt(3) / (16 * pi))

    # On one parent face the Gram form is (1-c)I + c 11^T. Apply it to
    # differences of radially normalized labels to avoid subtracting close cosines.
    c = 1 / sqrt(5)
    norm = np.sqrt((1 - c) * np.sum(p * p, axis=1) + c * n**2)
    u = p / norm[:, None]
    a, b = edges.T
    du = u[a] - u[b]
    chord2 = radius**2 * ((1 - c) * np.sum(du**2, axis=1) + c * du.sum(axis=1) ** 2)
    side2 = chord2[slots.reshape(t.shape)]
    total = side2.sum(axis=1)
    four_area2 = total**2 - 2 * np.sum(side2**2, axis=1)
    if np.any(four_area2 <= 0):
        raise ValueError("degenerate chordal triangle")
    four_area = np.sqrt(four_area2)
    area = np.bincount(t.ravel(), weights=np.repeat(four_area, 3)) / (6 * sqrt(3))
    cot = (total[:, None] - 2 * side2) / four_area[:, None]
    weight = sqrt(3) / 2 * np.bincount(slots.ravel(), weights=cot.ravel())
    if np.any(weight <= 0):
        raise ValueError("nonpositive edge stiffness")
    xyz, opposite = _frame(p, adjacent)
    return Chart(edges, area, weight, radius, xyz, opposite)
