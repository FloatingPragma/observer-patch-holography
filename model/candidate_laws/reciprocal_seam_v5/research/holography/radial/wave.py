"""Exact finite wave inverse on a stack of angular meshes. No continuum metric."""

import numpy as np

# Oriented root faces in the Collider sphere-frame.js convention. Midpoints
# need only combinatorial labels. The two barycentric indices within a root
# are integer numerators for the triangular centre at denominator 3 * 2**level.
ROOTS = (
    (0, 11, 5),
    (0, 5, 1),
    (0, 1, 7),
    (0, 7, 10),
    (0, 10, 11),
    (1, 5, 9),
    (5, 11, 4),
    (11, 10, 2),
    (10, 7, 6),
    (7, 1, 8),
    (3, 9, 4),
    (3, 4, 2),
    (3, 2, 6),
    (3, 6, 8),
    (3, 8, 9),
    (4, 9, 5),
    (2, 4, 11),
    (6, 2, 10),
    (8, 6, 7),
    (9, 8, 1),
)


def angular_mesh(level):
    """Subdivide root triangles and match the opposite oriented sides."""
    triangles = np.eye(12, dtype=np.int64)[np.array(ROOTS)]
    for _ in range(level):
        a, b, c = triangles.transpose(1, 0, 2)
        ab, bc, ca = a + b, b + c, c + a
        groups = [(2 * a, ab, ca), (2 * b, bc, ab), (2 * c, ca, bc), (ab, bc, ca)]
        triangles = np.stack([np.stack(row, axis=1) for row in groups], axis=1).reshape(
            -1, 3, 12
        )
    darts = {}
    coords = []
    for i, tri in enumerate(triangles):
        r = i // 4**level
        coords.append((r, *map(int, tri.sum(axis=0)[list(ROOTS[r][:2])])))
        for s in range(3):
            darts[(tuple(tri[s]), tuple(tri[(s + 1) % 3]))] = (i, s)
    assert len(darts) == 3 * len(coords) and len(set(coords)) == len(coords)
    peers = np.empty((len(coords), 3), dtype=int)
    back = np.empty_like(peers)
    for (u, v), (i, s) in darts.items():
        peers[i, s], back[i, s] = darts[v, u]
    return coords, peers, back


def exposure(currents, rank):
    """Cumulative changes at the first, second and third local visits, held at closure."""
    assert np.array_equal(currents == -128, rank == 0)
    order = np.where(rank == 0, 65536, rank).argsort(axis=1)
    q = np.where(rank == 0, 0, currents)
    return np.take_along_axis(q, order, axis=1).cumsum(axis=1).T


def angular6(graph, x):
    """Six times (I - L/6) on three-neighbour cells."""
    return 3 * x + x[graph].sum(axis=1)


def profile36(graph, data, h=2):
    """Opening profile times 36. Reciprocal radial coupling 1/h."""
    if h not in (2, 3):
        raise ValueError("calibrated links have h=2 or 3")
    b, c, d = data
    qb = angular6(graph, b)
    f1 = 36 * h * b
    f2 = h**2 * (36 * c - 12 * qb)
    f3 = (
        h**3 * (36 * d - 18 * angular6(graph, c) + 3 * angular6(graph, qb) + 72 * b)
        - 72 * h * b
    )
    return np.stack((np.zeros_like(b), f1, f2, f3))


def forward(graph, f36, h=2, count=3):
    """Independent block propagation. Returned row t has denominator 36 * 6**t."""
    prev = np.zeros_like(f36)
    cur = f36
    trace = []
    if count not in (3, 4) or h not in (2, 3):
        raise ValueError("unsupported comparison")
    for _ in range(count):
        nxt = np.stack([angular6(graph, x) for x in cur]) - 36 * prev
        nxt[:-1] += (6 // h) * cur[1:]
        nxt[1:] += (6 // h) * cur[:-1]
        prev, cur = cur, nxt
        trace.append(cur[0])
    return np.stack(trace)


def observations(graph, rank, data):
    """Witness a first arrival at two or three, using actual local stops throughout."""
    b, c, d = data
    n = np.column_stack((np.arange(len(graph)), graph))
    steps = (rank > 0).sum(axis=1)
    covered = (steps[n] >= 1).all(axis=1)
    zero1 = (b[n] == 0).all(axis=1) & covered
    zero2 = (zero1[n]).all(axis=1) & ((c[n] == 0) & (steps[n] >= 2)).all(axis=1)
    return np.flatnonzero(zero1 & (c != 0) & (steps >= 2)), np.flatnonzero(
        zero2 & (d != 0) & (steps == 3)
    )


def third_signs(graph, rank, data):
    """Certified contradictions to all positive angular two-interior-layer closures."""
    b, c, d = data
    n = np.column_stack((np.arange(len(graph)), graph))
    steps = (rank > 0).sum(axis=1)
    coverage = (
        (steps[n[n]] >= 1).all(axis=(1, 2)) & (steps[n] >= 2).all(axis=1) & (steps == 3)
    )
    cone = (b[n[n]] * d[:, None, None] >= 0).all(axis=(1, 2)) & (
        c[n] * d[:, None] <= 0
    ).all(axis=1)
    return np.flatnonzero(coverage & cone & (d != 0))
