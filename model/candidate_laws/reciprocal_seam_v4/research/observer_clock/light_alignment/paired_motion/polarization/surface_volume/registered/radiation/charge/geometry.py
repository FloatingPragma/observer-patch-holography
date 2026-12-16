"""Horizontal owner and face instruments from the two exterior panels."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse

from ..surface import plate
from ..........openwave.row_26 import q_exterior

HOMES = (1597151118, 1597151106)
GATES = ((1597177764, 1597177784), (1597177413, 1597177458))


@dataclass(frozen=True)
class Layer:
    divergence: sparse.csr_matrix
    face: sparse.csr_matrix
    area: np.ndarray
    owners: dict
    side: int

    def laplacian(self):
        return (self.divergence @ self.divergence.T).tocsr()


def incidence(count, a, b):
    """Orient every link once, including a zero column when both faces coincide."""
    k = np.arange(len(a))
    op = sparse.coo_matrix((np.r_[np.ones(len(k)), -np.ones(len(k))],
                            (np.r_[a, b], np.r_[k, k])), shape=(count, len(k))).tocsr()
    op.eliminate_zeros()
    return op


def build(side=48, registered=True):
    """The two triangles of each rhombus are an up and a down owner."""
    if side < 3:
        raise ValueError("Degenerate period")
    count = side**2

    def address(point):
        x, y = point
        return (x+side//2) % side*side+(y+side//2) % side

    mesh = np.arange(count).reshape(side, side)
    x, y = (np.roll(mesh, -1, axis=i).ravel() for i in range(2))
    down = np.roll(mesh, (-1, -1), axis=(0, 1)).ravel()
    start = np.vstack((mesh.ravel(), x, y))
    end = np.roll(start, -1, axis=0)
    tail = np.tile(mesh.ravel(), 3)
    head = count+np.concatenate((np.roll(mesh, 1, axis=1).ravel(), mesh.ravel(),
                                np.roll(mesh, 1, axis=0).ravel()))
    a, b = start.ravel(), end.ravel()
    keep = np.ones(3*count, bool)
    ids = {}
    if registered:
        graph, kicks, _ = q_exterior.apparatus()
        if (kicks[1], q_exterior.q.CLOCK) != GATES:
            raise ValueError("Check both archived gate assignments")
        patch = plate.unfold(graph, GATES)
        sheet = plate.extend(patch, side)
        group, area = sheet.group, sheet.area
        lookup = {frozenset(tri): k for k, tri in
                  enumerate(np.vstack((start.T, np.column_stack((down, y, x)))))}
        for owner, row in graph.rows.items():
            vertices = [address(patch.darts[owner, abs(n)]) for n in row]
            ids[owner] = lookup[frozenset(vertices)]
        edges = {frozenset((i, j)): k for k, (i, j) in enumerate(zip(a, b, strict=True))}
        for (u, v), on in patch.status.items():
            keep[edges[frozenset((address(u), address(v)))]] = on
        for owner, row in graph.rows.items():
            for n in row:
                if abs(n) not in ids:
                    continue
                u = address(patch.darts[owner, abs(n)])
                v = address(patch.darts[abs(n), owner])
                k = edges[frozenset((u, v))]
                pair = (tail[k], head[k]) if u == a[k] else (head[k], tail[k])
                if pair != (ids[owner], ids[abs(n)]) or keep[k] != (n > 0):
                    raise ValueError("Misidentified owner, orientation or enrollment")
    else:
        area, group = np.ones(count), np.arange(count)
    d = incidence(2*count, tail[keep], head[keep])
    c = incidence(len(area), group[a[keep]], group[b[keep]])
    if (d @ c.T).nnz or (registered and (c @ c.T-sheet.lap).nnz):
        raise ValueError("Curl changes charge or loses surface multiplicities")
    return Layer(d, c, area, ids, side)


def depth(size):
    """One common grounded conductor below the first layer, free at the last."""
    if size < 1:
        raise ValueError("Empty depth")
    return sparse.diags([1., -1.], [-1, 0], shape=(size, size), format="csr")


def product(layer, size, *, periodic=False):
    """Independent full operators on horizontal then vertical links."""
    d, c = layer.divergence, layer.face
    q = depth(size)
    if periodic:
        if size < 3:
            raise ValueError("Require distinct vertical neighbours")
        q = q+sparse.csr_matrix(([1.], ([0], [size-1])), shape=q.shape)
    nodes, edges = d.shape
    levels = sparse.eye(size)
    div = sparse.hstack((sparse.kron(levels, d), sparse.kron(q.T, sparse.eye(nodes))))
    horizontal = sparse.hstack((sparse.kron(levels, c),
                                sparse.csr_matrix((size*c.shape[0], size*nodes))))
    vertical = sparse.hstack((sparse.kron(q, sparse.eye(edges)), -sparse.kron(levels, d.T)))
    return tuple(op.tocsr() for op in (div, horizontal, vertical))
