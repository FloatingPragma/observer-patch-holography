"""Local geometry for Phase Ledger's optional Spin(2) search controls.

Adapted from model/candidate_laws/reciprocal_seam_v6/geometry.py at the tag
archive-reciprocal-seam-v6-2026-12-18. Only the search arms A5, A6 and A7
use this supplied geometry. The core seam law does not import it.
"""

import math

import numpy as np
from scipy.sparse import coo_matrix, diags

from model.candidate_laws.reciprocal_seam_v5 import spheres

from .law import corner_loops, corners_of


def _verify_spin_transport(g: dict):
    """Verify exact Hermiticity identity and positive Spin(2) holonomy around every dual face."""
    ei, ej = g["ei"], g["ej"]
    th_ij, th_ji = g["th_ij"], g["th_ji"]
    om = g["omega_ij"]

    lhs = np.exp(-1j * th_ij) * om.conj()
    rhs = -om * np.exp(-1j * th_ji)
    herm_err = float(np.max(np.abs(lhs - rhs)))
    assert herm_err < 1e-12, f"spin transport Hermiticity identity failed: {herm_err}"

    edge_phase = {}
    for k in range(len(ei)):
        edge_phase[(int(ei[k]), int(ej[k]))] = complex(om[k])
        edge_phase[(int(ej[k]), int(ei[k]))] = complex(om[k].conj())

    min_re = 2.0
    total_holonomy = 0.0
    for seq in g["corner_loops"]:
        prod = 1.0 + 0.0j
        m = len(seq)
        for idx in range(m):
            a = seq[idx]
            b = seq[(idx + 1) % m]
            prod *= edge_phase[(b, a)]
        min_re = min(min_re, prod.real)
        total_holonomy += -2.0 * math.atan2(prod.imag, prod.real)

    assert min_re > 0.5, f"spurious Z_2 defect on a face: min Re(prod)={min_re}"
    gb_err = abs(abs(total_holonomy) - 4.0 * math.pi)
    assert gb_err < 1e-10, f"Gauss-Bonnet holonomy mismatch: {gb_err}"
    return dict(herm_err=herm_err, min_face_cos_half=min_re, gauss_bonnet_err=gb_err)


def _discrete_spin_signs(
    ei: np.ndarray,
    ej: np.ndarray,
    loops: list[list[int]],
    base_phase: np.ndarray,
) -> np.ndarray:
    """Choose a lift by clearing face sign defects along a dual spanning tree."""
    from collections import deque

    n_e = len(ei)
    edge_id = {}
    for k in range(n_e):
        edge_id[(int(ei[k]), int(ej[k]))] = (k, +1)
        edge_id[(int(ej[k]), int(ei[k]))] = (k, -1)

    F = len(loops)
    edge_faces: list[list[int]] = [[] for _ in range(n_e)]
    face_defect = np.zeros(F, dtype=int)
    for f, seq in enumerate(loops):
        prod = 1.0 + 0.0j
        m = len(seq)
        for idx in range(m):
            k, sgn = edge_id[(seq[(idx + 1) % m], seq[idx])]
            edge_faces[k].append(f)
            prod *= base_phase[k] if sgn == +1 else np.conj(base_phase[k])
        face_defect[f] = 1 if prod.real < 0.0 else 0
    assert int(face_defect.sum()) % 2 == 0, f"odd total Z_2 face defects: {int(face_defect.sum())}"

    dual_adj: list[list[tuple[int, int]]] = [[] for _ in range(F)]
    for k in range(n_e):
        f0, f1 = edge_faces[k]
        dual_adj[f0].append((f1, k))
        dual_adj[f1].append((f0, k))

    parent = [-1] * F
    parent_edge = [-1] * F
    order = []
    seen = [False] * F
    seen[0] = True
    q = deque([0])
    while q:
        u = q.popleft()
        order.append(u)
        for v, k in dual_adj[u]:
            if not seen[v]:
                seen[v] = True
                parent[v] = u
                parent_edge[v] = k
                q.append(v)

    eps = np.ones(n_e, dtype=float)
    def_cur = face_defect.copy()
    for u in reversed(order[1:]):
        if def_cur[u] % 2 == 1:
            eps[parent_edge[u]] *= -1.0
            def_cur[u] ^= 1
            def_cur[parent[u]] ^= 1
    assert def_cur[0] % 2 == 0
    return eps


def load_intrinsic_sphere(level: int, use_yamabe: bool = True) -> dict:
    """Compute Spin(2) phases from slots and optional smoothed area weights.

    These are conventions for the search controls. The linear Laplacian solve
    does not prove constant curvature or calibrate an observer's distances.
    """
    from scipy.sparse.linalg import spsolve

    board = spheres.preparation(level)
    nb = board["neighbors"].astype(np.int64)
    back = board["reverse"].astype(np.int64)
    n = len(nb)
    corner_tri, ring = corners_of(nb, back)
    loops = corner_loops(nb, back, corner_tri, ring)

    src = np.repeat(np.arange(n, dtype=np.int64), 3)
    slot = np.tile(np.arange(3, dtype=np.int64), n)
    dst = nb.ravel()
    keep = src < dst
    ei, ej, es = src[keep], dst[keep], slot[keep]
    et = back[ei, es]

    th_ij = (2.0 * math.pi / 3.0) * es
    th_ji = (2.0 * math.pi / 3.0) * et
    base_om = np.exp(0.5j * (th_ji - th_ij + math.pi))
    eps = _discrete_spin_signs(ei, ej, loops, base_om)
    omega_ij = eps * base_om

    if not use_yamabe:
        cell_area = np.full(n, 4.0 * math.pi / n, dtype=float)
        dual_len = 2.0 * np.sqrt(cell_area[ei] / math.sqrt(3.0))
        arc = dual_len / math.sqrt(3.0)
    else:
        K_cell = np.zeros(n, dtype=float)
        for i in range(n):
            for s in range(3):
                if int(ring[int(corner_tri[i, s])]) == 5:
                    K_cell[i] += (math.pi / 3.0) / 5.0
        K_bar = 4.0 * math.pi / n
        one = np.ones(len(ei), dtype=float)
        adj = coo_matrix((np.r_[one, one], (np.r_[ei, ej], np.r_[ej, ei])), shape=(n, n)).tocsr()
        L_g = (diags(np.full(n, 3.0)) - adj).tocsc() + diags(np.full(n, 1e-10))
        u = spsolve(L_g, -(K_cell - K_bar) / math.sqrt(3.0))
        u -= float(np.mean(u))
        cell_area = np.exp(2.0 * u)
        cell_area *= (4.0 * math.pi) / float(np.sum(cell_area))
        dual_len = 2.0 * ((cell_area[ei] * cell_area[ej]) ** 0.25) / (3.0 ** 0.25)
        arc = dual_len / math.sqrt(3.0)

    g = dict(
        n=n, ei=ei, ej=ej, arc=arc, dual_len=dual_len, cell_area=cell_area,
        th_ij=th_ij, th_ji=th_ji, omega_ij=omega_ij, corner_loops=loops,
    )
    g["spin_check"] = _verify_spin_transport(g)
    return g
