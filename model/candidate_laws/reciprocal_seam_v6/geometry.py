"""Voronoi dual geometry and exact SU(2)/Spin(2) frame transport on deposited echosahedral spheres."""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh

from model.candidate_laws.reciprocal_seam_v5 import spheres


def corners_of(nb: np.ndarray, back: np.ndarray):
    """Identify the 10*4^L + 2 dual corners (5- or 6-cell rings) of a complete sphere."""
    n = len(nb)
    d = np.arange(3 * n, dtype=np.int64)
    nxt = 3 * nb[d // 3, d % 3] + (back[d // 3, d % 3] + 1) % 3
    m, x = d.copy(), nxt.copy()
    for _ in range(7):
        m = np.minimum(m, x)
        x = nxt[x]
    _, corner = np.unique(m, return_inverse=True)
    ring = np.bincount(corner)
    assert set(np.unique(ring).tolist()) <= {5, 6}, f"unexpected ring sizes {np.unique(ring)}"
    return corner.reshape(n, 3), ring


def corner_loops(nb: np.ndarray, back: np.ndarray, corner_tri: np.ndarray, ring: np.ndarray):
    """Return oriented cell cycles around each of the F = 10*4^L + 2 dual corners (5- or 6-cell faces)."""
    n = len(nb)
    F = len(ring)
    visited = np.zeros(F, dtype=bool)
    loops: list[list[int]] = [[] for _ in range(F)]
    for c in range(n):
        for s in range(3):
            f = int(corner_tri[c, s])
            if visited[f]:
                continue
            visited[f] = True
            cur_c, cur_s = c, s
            seq = []
            for _ in range(int(ring[f])):
                seq.append(cur_c)
                nxt_c = int(nb[cur_c, cur_s])
                nxt_s = (int(back[cur_c, cur_s]) + 1) % 3
                cur_c, cur_s = nxt_c, nxt_s
            assert cur_c == c and cur_s == s, f"corner loop {f} failed to close"
            loops[f] = seq
    return loops


def embed_sphere(nb: np.ndarray, back: np.ndarray):
    """Canonical unit-sphere embedding of corners and spherical circumcenters from the l=1 harmonic triplet."""
    corner_tri, ring = corners_of(nb, back)
    F = len(ring)
    u = np.concatenate([corner_tri[:, 0], corner_tri[:, 1], corner_tri[:, 2]])
    v = np.concatenate([corner_tri[:, 1], corner_tri[:, 2], corner_tri[:, 0]])
    a = np.minimum(u, v)
    b = np.maximum(u, v)
    key = a * F + b
    _, idx = np.unique(key, return_index=True)
    a, b = a[idx], b[idx]
    one = np.ones(len(a), dtype=float)
    adj = coo_matrix((np.r_[one, one], (np.r_[a, b], np.r_[b, a])), shape=(F, F)).tocsr()
    deg = np.asarray(adj.sum(1)).ravel()
    Lmat = (diags(deg) - adj).tocsc()
    area = ring.astype(float) / 6.0
    if F <= 1000:
        _, vecs = eigh(Lmat.toarray(), np.diag(area))
    else:
        vals, vecs = eigsh(Lmat, k=6, M=diags(area).tocsc(), sigma=-1e-4, which="LM")
        o = np.argsort(vals)
        vecs = vecs[:, o]
    X = vecs[:, 1:4] * np.sqrt(area)[:, None]
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    # Spherical circumcenter C_i of each corner triangle gives an exact Voronoi dual mesh.
    v0, v1, v2 = X[corner_tri[:, 0]], X[corner_tri[:, 1]], X[corner_tri[:, 2]]
    C = np.cross(v1 - v0, v2 - v0)
    bary = v0 + v1 + v2
    sgn = np.where(np.einsum("ij,ij->i", C, bary) >= 0.0, 1.0, -1.0)
    C = C * sgn[:, None]
    C /= np.linalg.norm(C, axis=1, keepdims=True)
    r0 = C[nb[:, 0]] - C
    r1 = C[nb[:, 1]] - C
    orient = np.einsum("ij,ij->i", np.cross(r0, r1), C)
    if np.mean(orient) < 0:
        X = -X
        C = -C
        orient = -orient
    return X, C, corner_tri, ring, float(np.mean(orient > 0))


def su2_stereographic_frame(C: np.ndarray):
    """Exact smooth SU(2) frame lift S_i on S^2 \\ {south pole} and tangent basis (e1, e2)."""
    pole = np.array([0.137, -0.211, -0.9678], dtype=float)
    pole /= np.linalg.norm(pole)
    N = -pole
    tmp = np.array([1.0, 0.0, 0.0])
    U = tmp - np.dot(tmp, N) * N
    U /= np.linalg.norm(U)
    V = np.cross(N, U)
    B = np.vstack([U, V, N])

    x = C @ U
    y = C @ V
    z = C @ N
    assert np.min(1.0 + z) > 1e-6, "a cell landed on the stereographic south pole"

    den = 1.0 + z
    e1_uvn = np.column_stack([1.0 - x * x / den, -x * y / den, -x])
    e2_uvn = np.column_stack([-x * y / den, 1.0 - y * y / den, -y])
    e1 = e1_uvn @ B
    e2 = e2_uvn @ B

    inv = 1.0 / np.sqrt(2.0 * den)
    S = np.zeros((len(C), 2, 2), dtype=complex)
    S[:, 0, 0] = (1.0 + z) * inv
    S[:, 1, 1] = (1.0 + z) * inv
    S[:, 0, 1] = (-x + 1j * y) * inv
    S[:, 1, 0] = (x + 1j * y) * inv
    return S, e1, e2, B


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


def load_sphere(level: int):
    """Load deposited Level L sphere with Voronoi dual geometry, Spin(2) transport and v5 enrollment."""
    board = spheres.preparation(level)
    nb = board["neighbors"].astype(np.int64)
    back = board["reverse"].astype(np.int64)
    rows = board["primary_rows"]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    enrolled_slot = depth > 0

    X, C, corner_tri, ring, pos_orient = embed_sphere(nb, back)
    loops = corner_loops(nb, back, corner_tri, ring)
    S, e1, e2, B = su2_stereographic_frame(C)

    n = len(nb)
    src = np.repeat(np.arange(n, dtype=np.int64), 3)
    slot = np.tile(np.arange(3, dtype=np.int64), n)
    dst = nb.ravel()
    enr = enrolled_slot.ravel()
    keep = src < dst
    ei, ej, es, eenr = src[keep], dst[keep], slot[keep], enr[keep]
    et = back[ei, es]

    dot = np.einsum("ij,ij->i", C[ei], C[ej])
    arc = np.arccos(np.clip(dot, -1.0, 1.0))
    t_ij = C[ej] - dot[:, None] * C[ei]
    t_ij /= np.linalg.norm(t_ij, axis=1, keepdims=True)
    t_ji = C[ei] - dot[:, None] * C[ej]
    t_ji /= np.linalg.norm(t_ji, axis=1, keepdims=True)

    th_ij = np.arctan2(np.einsum("ij,ij->i", t_ij, e2[ei]), np.einsum("ij,ij->i", t_ij, e1[ei]))
    th_ji = np.arctan2(np.einsum("ij,ij->i", t_ji, e2[ej]), np.einsum("ij,ij->i", t_ji, e1[ej]))

    cross_ji = np.cross(C[ej], C[ei])
    k_vec = cross_ji / np.linalg.norm(cross_ji, axis=1, keepdims=True)
    k_uvn = k_vec @ B.T
    ch = np.cos(0.5 * arc)
    sh = np.sin(0.5 * arc)
    U_geo = np.zeros((len(ei), 2, 2), dtype=complex)
    U_geo[:, 0, 0] = ch - 1j * sh * k_uvn[:, 2]
    U_geo[:, 1, 1] = ch + 1j * sh * k_uvn[:, 2]
    U_geo[:, 0, 1] = -1j * sh * (k_uvn[:, 0] - 1j * k_uvn[:, 1])
    U_geo[:, 1, 0] = -1j * sh * (k_uvn[:, 0] + 1j * k_uvn[:, 1])

    Si_dag = np.conj(np.swapaxes(S[ei], -1, -2))
    Omega_mat = Si_dag @ U_geo @ S[ej]
    off_diag = max(float(np.max(np.abs(Omega_mat[:, 0, 1]))), float(np.max(np.abs(Omega_mat[:, 1, 0]))))
    assert off_diag < 1e-12, f"Omega_ij not diagonal in Spin(2): {off_diag}"
    omega_ij = Omega_mat[:, 0, 0]
    omega_ij /= np.abs(omega_ij)

    v0, v1, v2 = X[corner_tri[:, 0]], X[corner_tri[:, 1]], X[corner_tri[:, 2]]
    num = np.abs(np.einsum("ij,ij->i", v0, np.cross(v1, v2)))
    den = (
        1.0
        + np.einsum("ij,ij->i", v0, v1)
        + np.einsum("ij,ij->i", v1, v2)
        + np.einsum("ij,ij->i", v2, v0)
    )
    cell_area = 2.0 * np.arctan2(num, den)

    dual_len = np.empty(len(ei), dtype=float)
    for k in range(len(ei)):
        shared = np.intersect1d(corner_tri[ei[k]], corner_tri[ej[k]])
        assert len(shared) == 2
        c_dot = float(np.dot(X[shared[0]], X[shared[1]]))
        dual_len[k] = math.acos(max(-1.0, min(1.0, c_dot)))

    g = dict(
        level=level,
        n=n,
        nb=nb,
        back=back,
        mouths=board["mouths"].astype(np.int64),
        ballot=ballot,
        enrolled_slot=enrolled_slot,
        X=X,
        C=C,
        corner_tri=corner_tri,
        ring=ring,
        corner_loops=loops,
        S=S,
        e1=e1,
        e2=e2,
        B=B,
        ei=ei,
        ej=ej,
        es=es,
        et=et,
        eenr=eenr,
        arc=arc,
        dual_len=dual_len,
        cell_area=cell_area,
        th_ij=th_ij,
        th_ji=th_ji,
        omega_ij=omega_ij,
        pos_orient=pos_orient,
    )
    g["spin_check"] = _verify_spin_transport(g)
    return g


def build_scalar_laplacian(g: dict, enrolled_only: bool = False):
    """Area-symmetrized Voronoi scalar Laplacian on cell circumcenters (continuum S^2: l(l+1))."""
    n = g["n"]
    mask = g["eenr"] if enrolled_only else np.ones(len(g["ei"]), dtype=bool)
    ei, ej = g["ei"][mask], g["ej"][mask]
    w_edge = g["dual_len"][mask] / g["arc"][mask]
    area = g["cell_area"]

    diag = np.zeros(n, dtype=float)
    np.add.at(diag, ei, w_edge)
    np.add.at(diag, ej, w_edge)
    diag /= area

    off = -w_edge / np.sqrt(area[ei] * area[ej])
    idx = np.arange(n, dtype=np.int64)
    rows = np.concatenate([idx, ei, ej])
    cols = np.concatenate([idx, ej, ei])
    vals = np.concatenate([diag, off, off])
    return coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()


def build_wilson_dirac(
    g: dict,
    mass: float = 0.0,
    wilson_r: float = 1.0,
    use_spin_connection: bool = True,
    enrolled_only: bool = False,
    u1_phases: np.ndarray | None = None,
    restrict_giant_component: bool = False,
):
    """Sparse curved-sphere Wilson-Dirac repair Hamiltonian H_D (2N x 2N, Hermitian).

    Continuum massless eigenvalues on unit S^2 are +/-(j + 1/2) = +/-1 (x2), +/-2 (x4), +/-3 (x6), ...
    """
    n = g["n"]
    mask = g["eenr"] if enrolled_only else np.ones(len(g["ei"]), dtype=bool)
    ei, ej = g["ei"][mask], g["ej"][mask]
    th_ij = g["th_ij"][mask]
    th_ji = g["th_ji"][mask]
    om = g["omega_ij"][mask] if use_spin_connection else np.ones(int(mask.sum()), dtype=complex)
    dual_len = g["dual_len"][mask]
    arc = g["arc"][mask]
    area = g["cell_area"]
    u1 = np.ones(len(ei), dtype=complex) if u1_phases is None else np.exp(1j * u1_phases[mask])

    if restrict_giant_component:
        one = np.ones(len(ei), dtype=float)
        adj = coo_matrix((np.r_[one, one], (np.r_[ei, ej], np.r_[ej, ei])), shape=(n, n)).tocsr()
        _, labels = connected_components(adj, directed=False)
        counts = np.bincount(labels)
        giant = int(np.argmax(counts))
        keep_cells = np.flatnonzero(labels == giant)
        remap = np.full(n, -1, dtype=np.int64)
        remap[keep_cells] = np.arange(len(keep_cells), dtype=np.int64)
        e_keep = (remap[ei] >= 0) & (remap[ej] >= 0)
        ei = remap[ei[e_keep]]
        ej = remap[ej[e_keep]]
        th_ij = th_ij[e_keep]
        th_ji = th_ji[e_keep]
        om = om[e_keep]
        dual_len = dual_len[e_keep]
        arc = arc[e_keep]
        u1 = u1[e_keep]
        area = area[keep_cells]
        n = len(keep_cells)

    w_dirac = dual_len / (2.0 * np.sqrt(area[ei] * area[ej]))
    a_mean = float(np.mean(g["arc"]))
    w_wilson_edge = 0.5 * wilson_r * a_mean * (dual_len / arc)

    k01_ij = -1j * w_dirac * np.exp(-1j * th_ij) * om.conj() * u1
    k10_ij = -1j * w_dirac * np.exp(+1j * th_ij) * om * u1
    k01_ji = -1j * w_dirac * np.exp(-1j * th_ji) * om * u1.conj()
    k10_ji = -1j * w_dirac * np.exp(+1j * th_ji) * om.conj() * u1.conj()

    b01_ij = 0.5 * (k01_ij + k10_ji.conj())
    b10_ij = 0.5 * (k10_ij + k01_ji.conj())

    ww_off = w_wilson_edge / np.sqrt(area[ei] * area[ej])
    w00_ij = -ww_off * om * u1
    w11_ij = +ww_off * om.conj() * u1

    diag_w = np.zeros(n, dtype=float)
    np.add.at(diag_w, ei, w_wilson_edge)
    np.add.at(diag_w, ej, w_wilson_edge)
    diag_w /= area

    rows = []
    cols = []
    vals = []

    idx_cells = np.arange(n, dtype=np.int64)
    d_tot = mass + diag_w
    rows.extend([2 * idx_cells, 2 * idx_cells + 1])
    cols.extend([2 * idx_cells, 2 * idx_cells + 1])
    vals.extend([d_tot.astype(complex), (-d_tot).astype(complex)])

    for (r_off, c_off, v_arr) in [
        (0, 0, w00_ij),
        (1, 1, w11_ij),
        (0, 1, b01_ij),
        (1, 0, b10_ij),
    ]:
        ri = 2 * ei + r_off
        cj = 2 * ej + c_off
        rows.extend([ri, cj])
        cols.extend([cj, ri])
        vals.extend([v_arr, v_arr.conj()])

    H = coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(2 * n, 2 * n),
    ).tocsr()
    asym = float(np.abs((H - H.getH()).data).max()) if (H - H.getH()).nnz else 0.0
    assert asym < 1e-12, f"Dirac Hamiltonian asymmetry {asym}"
    return H


# =============================================================================
# Zero-coordinate combinatorial Spin(2) + intrinsic graph Yamabe geometry (D1 / D1b)
# =============================================================================
def _discrete_spin_signs(
    ei: np.ndarray,
    ej: np.ndarray,
    loops: list[list[int]],
    base_phase: np.ndarray,
) -> np.ndarray:
    """Unique Z_2 spin structure signs eps_e in {+1, -1} on the simply connected dual graph (H^1(S^2, Z_2) = 0).

    Clears every Z_2 face defect so all hexagons have holonomy +1 (flat) and all twelve pentagons
    have holonomy exp(+/- i pi/6) (Regge curvature pi/3, total Gauss-Bonnet 4*pi) with zero 3D coordinates.
    """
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
    """Load deposited Level L sphere using strictly zero-coordinate combinatorial Spin(2) transport.

    Uses only the discrete trivalent gateway indices (es, et in {0, 1, 2}) and the unique dual-graph Z_2
    spin structure (no 3D embedding, no Voronoi circumcenters, no stereographic south pole). When
    use_yamabe is True (D1b), one unweighted graph-Laplacian solve smooths the twelve pentagon cone
    angles into constant positive curvature; when False (D1), uniform unit cell areas are used.
    """
    from scipy.sparse.linalg import spsolve

    board = spheres.preparation(level)
    nb = board["neighbors"].astype(np.int64)
    back = board["reverse"].astype(np.int64)
    rows = board["primary_rows"]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    enrolled_slot = depth > 0

    n = len(nb)
    corner_tri, ring = corners_of(nb, back)
    loops = corner_loops(nb, back, corner_tri, ring)

    src = np.repeat(np.arange(n, dtype=np.int64), 3)
    slot = np.tile(np.arange(3, dtype=np.int64), n)
    dst = nb.ravel()
    enr = enrolled_slot.ravel()
    keep = src < dst
    ei, ej, es, eenr = src[keep], dst[keep], slot[keep], enr[keep]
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

    face_area = np.zeros(len(loops), dtype=float)
    for f, seq in enumerate(loops):
        face_area[f] = sum(cell_area[c] / 3.0 for c in seq)
    face_area *= (4.0 * math.pi) / float(np.sum(face_area))

    g = dict(
        level=level,
        n=n,
        nb=nb,
        back=back,
        mouths=board["mouths"].astype(np.int64),
        ballot=ballot,
        enrolled_slot=enrolled_slot,
        corner_tri=corner_tri,
        ring=ring,
        corner_loops=loops,
        ei=ei,
        ej=ej,
        es=es,
        et=et,
        eenr=eenr,
        arc=arc,
        dual_len=dual_len,
        cell_area=cell_area,
        face_area=face_area,
        th_ij=th_ij,
        th_ji=th_ji,
        omega_ij=omega_ij,
        use_yamabe=use_yamabe,
        intrinsic_zero_coordinate=True,
    )
    g["spin_check"] = _verify_spin_transport(g)
    return g


def build_monopole_u1_phases(g: dict, flux_quanta: int) -> np.ndarray:
    """Build exact discrete U(1) seam phases giving uniform magnetic flux 2*pi*Q_m across dual faces."""
    from collections import deque

    if flux_quanta == 0:
        return np.zeros(len(g["ei"]), dtype=float)
    ei, ej = g["ei"], g["ej"]
    loops = g["corner_loops"]
    n_e = len(ei)
    F = len(loops)

    if "face_area" in g:
        fa = g["face_area"]
    else:
        fa = np.array([sum(g["cell_area"][c] / 3.0 for c in seq) for seq in loops], dtype=float)
    target = (2.0 * math.pi * flux_quanta) * (fa / float(np.sum(fa)))

    edge_id = {}
    for k in range(n_e):
        edge_id[(int(ei[k]), int(ej[k]))] = (k, +1)
        edge_id[(int(ej[k]), int(ei[k]))] = (k, -1)

    edge_faces: list[list[tuple[int, int]]] = [[] for _ in range(n_e)]
    for f, seq in enumerate(loops):
        m = len(seq)
        for idx in range(m):
            k, sgn = edge_id[(seq[(idx + 1) % m], seq[idx])]
            edge_faces[k].append((f, sgn))

    dual_adj: list[list[tuple[int, int, int]]] = [[] for _ in range(F)]
    for k in range(n_e):
        (f0, s0), (f1, s1) = edge_faces[k]
        assert s0 == -s1
        dual_adj[f0].append((f1, k, s0))
        dual_adj[f1].append((f0, k, s1))

    parent = [-1] * F
    parent_edge = [-1] * F
    parent_sign = [0] * F
    order = []
    seen = [False] * F
    seen[0] = True
    q = deque([0])
    while q:
        u = q.popleft()
        order.append(u)
        for v, k, sv in dual_adj[u]:
            if not seen[v]:
                seen[v] = True
                parent[v] = u
                parent_edge[v] = k
                parent_sign[v] = -sv
                q.append(v)

    A = np.zeros(n_e, dtype=float)
    rem = target.copy()
    for v in reversed(order[1:]):
        k = parent_edge[v]
        A[k] = parent_sign[v] * rem[v]
        rem[parent[v]] += rem[v]
    assert abs(rem[0] - 2.0 * math.pi * flux_quanta) < 1e-10
    return A


def build_magnetic_scalar_laplacian(g: dict, u1_phases: np.ndarray | None = None):
    """Area-symmetrized magnetic scalar Laplacian on cell circumcenters/Yamabe areas (g = 0 spin-0 control)."""
    n = g["n"]
    ei, ej = g["ei"], g["ej"]
    w_edge = g["dual_len"] / g["arc"]
    area = g["cell_area"]
    u1 = np.ones(len(ei), dtype=complex) if u1_phases is None else np.exp(1j * u1_phases)
    diag = np.zeros(n, dtype=float)
    np.add.at(diag, ei, w_edge)
    np.add.at(diag, ej, w_edge)
    diag /= area
    off = -w_edge * u1 / np.sqrt(area[ei] * area[ej])
    idx = np.arange(n, dtype=np.int64)
    rows = np.concatenate([idx, ei, ej])
    cols = np.concatenate([idx, ej, ei])
    vals = np.concatenate([diag.astype(complex), off, off.conj()])
    return coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
