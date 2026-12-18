"""The complete three-contact sphere of level L and the screen field on it.

Cells are the 20*4^L triangles of the L-times subdivided icosahedron. Two cells
form a contact (seam) when they share an edge; every contact is enrolled.
Corners are the 10*4^L+2 vertices, rings of six cells or, at twelve places,
five. The seam s across the edge (a, b) of cell i, taken counterclockwise seen
from outside, runs from i to the other cell j and reads (C q)_s = q_b - q_a.
D is the cell-seam incidence (+1 at the cell a seam leaves), so D C = 0.
A_f = (number of cells around f) / 6, as in the screen paper.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

GOLDEN = (1 + 5**0.5) / 2


def _icosahedron():
    v = np.array(
        [
            (-1, GOLDEN, 0), (1, GOLDEN, 0), (-1, -GOLDEN, 0), (1, -GOLDEN, 0),
            (0, -1, GOLDEN), (0, 1, GOLDEN), (0, -1, -GOLDEN), (0, 1, -GOLDEN),
            (GOLDEN, 0, -1), (GOLDEN, 0, 1), (-GOLDEN, 0, -1), (-GOLDEN, 0, 1),
        ],
        float,
    )
    f = [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ]
    return v, np.array(f, np.int64)


@dataclass(frozen=True, eq=False)
class Sphere:
    level: int
    flat: np.ndarray  # corner positions on the surface of the icosahedron (edge 2)
    pos: np.ndarray  # corner positions projected on the unit sphere
    tri: np.ndarray  # cells: corner triples, counterclockwise from outside
    nb: np.ndarray  # cell -> three neighbouring cells (seam order)
    seam_cells: np.ndarray  # seam -> (from cell, to cell)
    seam_corners: np.ndarray  # seam -> (a, b): (C q)_s = q_b - q_a
    C: sp.csr_matrix  # seams x corners
    D: sp.csr_matrix  # cells x seams
    area: np.ndarray  # A_f
    icoface: np.ndarray  # cell -> index of its icosahedral face

    @property
    def cells(self):
        return len(self.tri)

    @property
    def corners(self):
        return len(self.area)

    @property
    def seams(self):
        return len(self.seam_cells)


@lru_cache(maxsize=None)
def sphere(level: int) -> Sphere:
    v, faces = _icosahedron()
    verts = [x for x in v]
    tri = [tuple(t) for t in faces]
    icoface = list(range(20))
    for _ in range(level):
        mid = {}

        def m(a, b):
            key = (a, b) if a < b else (b, a)
            if key not in mid:
                mid[key] = len(verts)
                verts.append(0.5 * (verts[a] + verts[b]))
            return mid[key]

        new, newface = [], []
        for t, fi in zip(tri, icoface):
            a, b, c = t
            ab, bc, ca = m(a, b), m(b, c), m(c, a)
            new += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
            newface += [fi] * 4
        tri, icoface = new, newface
    flat = np.array(verts)
    pos = flat / np.linalg.norm(flat, axis=1, keepdims=True)
    tri = np.array(tri, np.int64)
    # orientation: counterclockwise seen from outside
    n = np.cross(pos[tri[:, 1]] - pos[tri[:, 0]], pos[tri[:, 2]] - pos[tri[:, 0]])
    flip = np.einsum("ij,ij->i", n, pos[tri].mean(1)) < 0
    tri[flip] = tri[flip][:, [0, 2, 1]]

    edge_owner = {}
    seam_cells, seam_corners = [], []
    nb = -np.ones((len(tri), 3), np.int64)
    for i, (a, b, c) in enumerate(tri):
        for k, (x, y) in enumerate(((a, b), (b, c), (c, a))):
            key = (min(x, y), max(x, y))
            if key in edge_owner:
                j, kk, s = edge_owner.pop(key)
                nb[i, k], nb[j, kk] = j, i
            else:
                s = len(seam_cells)
                edge_owner[key] = (i, k, s)
                seam_cells.append((i, -1))
                seam_corners.append((x, y))
    assert not edge_owner
    seam_cells = np.array(seam_cells, np.int64)
    seam_corners = np.array(seam_corners, np.int64)
    # second cell of each seam
    for i in range(len(tri)):
        for k in range(3):
            j = nb[i, k]
            a, b = tri[i][k], tri[i][(k + 1) % 3]
            # find seam index by corners
    lookup = {(int(a), int(b)): s for s, (a, b) in enumerate(seam_corners)}
    for i, (a, b, c) in enumerate(tri):
        for x, y in ((a, b), (b, c), (c, a)):
            if (int(y), int(x)) in lookup:
                s = lookup[(int(y), int(x))]
                seam_cells[s, 1] = i
    assert (seam_cells[:, 1] >= 0).all()
    ns, nc, nf = len(seam_cells), len(tri), len(flat)
    rows = np.repeat(np.arange(ns), 2)
    C = sp.csr_matrix(
        (np.tile([-1.0, 1.0], ns), (rows, seam_corners.ravel())), shape=(ns, nf)
    )
    D = sp.csr_matrix(
        (np.tile([1.0, -1.0], ns), (seam_cells.ravel(), rows)), shape=(nc, ns)
    )
    ring = np.bincount(tri.ravel(), minlength=nf)
    area = ring / 6.0
    S = Sphere(level, flat, pos, tri, nb, seam_cells, seam_corners, C, D, area,
               np.array(icoface, np.int64))
    _check(S)
    return S


def _check(S: Sphere):
    L = S.level
    assert S.cells == 20 * 4**L and S.corners == 10 * 4**L + 2 and S.seams == 30 * 4**L
    assert abs(S.D @ S.C).max() == 0
    ring = np.round(S.area * 6).astype(int)
    assert set(np.unique(ring)) <= {5, 6} and (ring == 5).sum() == 12
    # the corner identity of the screen paper: 18A - 2 C^T C = T^T T
    T = sp.csr_matrix(
        (np.ones(3 * S.cells), (np.repeat(np.arange(S.cells), 3), S.tri.ravel())),
        shape=(S.cells, S.corners),
    )
    lhs = 18 * sp.diags(S.area) - 2 * (S.C.T @ S.C)
    assert abs(lhs - T.T @ T).max() < 1e-12


@dataclass(frozen=True, eq=False)
class Modes:
    """Modes of A^{-1} C^T C, A-orthonormal: C^T C e_j = w_j A e_j."""

    sphere: Sphere
    w: np.ndarray
    e: np.ndarray  # corners x modes


@lru_cache(maxsize=None)
def modes(level: int) -> Modes:
    S = sphere(level)
    K = (S.C.T @ S.C).toarray()
    w, e = sla.eigh(K, np.diag(S.area))
    w[0] = 0.0
    assert w[1] > 1e-9 and w[-1] <= 9 + 1e-9
    return Modes(S, w, e)


H = 1.0 / 3.0  # the gain of the screen step (screen paper)


def step_angle(w, h=H):
    """Angle by which one step turns a mode of eigenvalue w."""
    return 2 * np.arcsin(0.5 * h * np.sqrt(w))


def vacuum_cov(w, h=H, kappa=1.0):
    """Ground state of Q = p^2 + w x^2 - h w x p for one mode, in (x, p) = (e^T A phi, e^T A b).

    Returns (<x^2>, <{x,p}>/2, <p^2>), the quiet state of the screen paper.
    """
    om = np.sqrt(w * (1 - h * h * w / 4))
    xx = kappa / (2 * om)
    xp = (h * w / 2) * xx
    pp = kappa * om / 2 + (h * w / 2) ** 2 * xx
    return xx, xp, pp
