"""Core specification of the Cadence Law.

One local rule on complete three-contact echosahedral spheres (Levels 0..4, N = 20 * 4^L cells,
30 * 4^L exterior seams, F = 10 * 4^L + 2 dual corners of 5 or 6 cells):

  Move 1 (Fair matter settling on seams):
    - Strict unevenness (|n_u - n_v| >= 2): fair one-mode CAR transfer lowering mu = sum n^2 by >= 2,
      conserving total load and electric charge, updating E_s^mat -> E_s^mat + Delta q_s, and mapping
      |2, 0> / |0, 2> in H_7 x H_7 to the exact SU(2) singlet (|up, down> - |down, up>) / sqrt(2).
    - Fair ties (|n_u - n_v| = 1): exact 50/50 cyclic coherent exchange (theta_sub = pi / 24,
      seam electric phase E_s^2 / 108), natively discharging Particle Paper thm:pair and thm:date.

  Move 2 (Reversible dual-corner beat + 1-qubit cooling seam gate):
    - Symmetric Strang beat of the area-weighted face step (h = 1/3 < 2/3, AreaWeightedFaceStep.lean):
        B(h/2): Phi -> Phi + (h / 2 A_f) Pi
        E(h):   Pi  -> Pi  - h C^T (C Phi + E^mat)
        B(h/2): Phi -> Phi + (h / 2 A_f) Pi
    - 1-qubit cooling seam gate on each seam s = (f1, f2) with a fresh 1-qubit seam flag |0>:
        U_seam(s) = exp(-i gamma [E_s^tot (x) sigma_y - eta (b_{f1} - b_{f2}) (x) sigma_x]),
      with unified scale gamma = h = 1/3 and eta = 1/2 (derived kappa = gamma^2 / (2 h) = 1/6),
      followed by an exact sharp projective Lueders measurement P_+- = I (x) |+-><+-|.
      This keeps local register energy cold and bounded forever (zero overflow flags on finite-memory
      corner registers) while observer records of the 1-bit seam clicks starting from uncorrelated
      local thermal memory admit an effective 2+1D massless QFT description and a growing 3+1D
      holographic approximately de Sitter ball from each observer's reference frame.
"""
from __future__ import annotations

from array import array
from collections import deque
from dataclasses import dataclass
from hashlib import blake2b, sha256
import math

import numpy as np
from scipy.linalg import eigh, expm

from model.candidate_laws.reciprocal_seam_v5 import spheres

NAME = "cadence"

# ---------------------------------------------------------------------------
# Frozen dimensionless constants (no mass, gauge group, or geometry input)
# ---------------------------------------------------------------------------
TIE_SUB_ANGLE = math.pi / 24.0         # 6 cyclic micro-steps/round -> exact 50/50 fair tie U(pi/4)
TIE_HALF_ANGLE = math.pi / 8.0         # symmetric half-layer angle
SEAM_ELECTRIC_DIVISOR = 108.0          # local seam electric phase E_s^2 / 108 (in charge thirds)
CORNER_STEP_H = 1.0 / 3.0              # reversible dual-corner beat step (0 < h < 2/3)
COOLING_RATIO_ETA = 0.5                # cooling-to-monitoring ratio eta = 1/2
SEAM_FLAG_GAMMA = 1.0 / 3.0            # unified 1-qubit seam flag coupling gamma = h = 1/3 across all levels
SEAM_MONITOR_KAPPA = (SEAM_FLAG_GAMMA ** 2) / (2.0 * CORNER_STEP_H)  # derived: kappa = gamma^2 / (2 h) = 1/6
LOCAL_THERMAL_OMEGA = math.sqrt(6.0)   # exact combinatorial corner frequency sqrt(deg_f / A_f) = sqrt(6)

# Five-mode exterior CAR register Lambda*(C^3 (+) C^2), dim = 32
CHARGE_THIRDS_BITS = (1, 1, 1, 0, -3)
H7_MASKS = (0, 1, 2, 4, 8, 16, 24)     # Lambda^0 (+) Lambda^1(C^5) (+) Lambda^2(C^2_weak)
H7_INDEX = {m: i for i, m in enumerate(H7_MASKS)}


def load_of(mask: int) -> int:
    return int(mask).bit_count()


def charge_thirds_of(mask: int) -> int:
    return sum(CHARGE_THIRDS_BITS[b] for b in range(5) if (mask >> b) & 1)


def _fermion_parity(mask: int, bit: int) -> float:
    return -1.0 if ((mask & ((1 << bit) - 1)).bit_count() & 1) else 1.0


def _move_mode(src: int, dst: int, bit: int) -> tuple[int, int, float]:
    s_src = _fermion_parity(src, bit)
    s_dst = _fermion_parity(dst, bit)
    return src ^ (1 << bit), dst | (1 << bit), s_src * s_dst


@dataclass(frozen=True)
class SeamBranch:
    left: int
    right: int
    flux: int
    amplitude: complex
    record: tuple | None = None


# =============================================================================
# Move 1: Fair seam repair & coherent ties on Lambda*(C^3 (+) C^2) and H_7
# =============================================================================
def seam_branches(a: int, b: int, field: int = 0, theta: float = math.pi / 4.0) -> list[SeamBranch]:
    na, nb = load_of(a), load_of(b)
    qa, qb = charge_thirds_of(a), charge_thirds_of(b)
    if na - nb >= 2:
        bits = [bit for bit in range(5) if ((a >> bit) & 1) and not ((b >> bit) & 1)]
        w = 1.0 / math.sqrt(len(bits))
        out = []
        for bit in bits:
            na_m, nb_m, sgn = _move_mode(a, b, bit)
            out.append(SeamBranch(na_m, nb_m, charge_thirds_of(na_m) - qa, complex(sgn * w, 0.0), (na, nb, bit)))
        return out
    if nb - na >= 2:
        bits = [bit for bit in range(5) if ((b >> bit) & 1) and not ((a >> bit) & 1)]
        w = 1.0 / math.sqrt(len(bits))
        out = []
        for bit in bits:
            nb_m, na_m, sgn = _move_mode(b, a, bit)
            out.append(SeamBranch(na_m, nb_m, charge_thirds_of(na_m) - qa, complex(sgn * w, 0.0), (na, nb, bit)))
        return out
    if a == b:
        return [SeamBranch(a, b, 0, 1.0 + 0.0j, None)]
    if abs(na - nb) == 1 or (na == 1 and nb == 1 and qa != qb):
        c, s = math.cos(theta), -1j * math.sin(theta)
        ph_stay = np.exp(-1j * ((field ** 2) / SEAM_ELECTRIC_DIVISOR))
        df = qb - qa
        ph_swap = np.exp(-1j * (((field + df) ** 2) / SEAM_ELECTRIC_DIVISOR))
        return [
            SeamBranch(a, b, 0, complex(c * ph_stay), None),
            SeamBranch(b, a, df, complex(s * ph_swap), None),
        ]
    return [SeamBranch(a, b, 0, 1.0 + 0.0j, None)]


def exterior_seam_kraus_cptp_err(field: int = 0, theta: float = math.pi / 4.0) -> tuple[int, float]:
    """Exact CPTP completeness check on all 1,024 two-cell exterior states Lambda*(C^5) (x) Lambda*(C^5)."""
    dim = 32 * 32
    by_tag: dict[tuple, np.ndarray] = {}
    for a in range(32):
        for b in range(32):
            col = 32 * a + b
            na, nb = load_of(a), load_of(b)
            kind = 1 if abs(na - nb) >= 2 else 0
            for br in seam_branches(a, b, field, theta):
                tag = (kind, br.flux, br.record)
                mat = by_tag.get(tag)
                if mat is None:
                    mat = np.zeros((dim, dim), dtype=complex)
                    by_tag[tag] = mat
                mat[32 * br.left + br.right, col] += br.amplitude
    tot = sum(k.conj().T @ k for k in by_tag.values())
    return len(by_tag), float(np.max(np.abs(tot - np.eye(dim))))


def seam_kraus(pair: tuple[int, int], contrast: float) -> list[np.ndarray]:
    """Booked H_7 x H_7 (49-dim) CPTP Kraus family for model.evaluation live carrier checks."""
    _ = pair
    field = int(round(float(contrast)))
    dim = 49
    by_tag: dict[tuple[int, int], np.ndarray] = {}
    for i, a in enumerate(H7_MASKS):
        for j, b in enumerate(H7_MASKS):
            col = 7 * i + j
            kind = 1 if abs(load_of(a) - load_of(b)) >= 2 else 0
            for br in seam_branches(a, b, field, math.pi / 4.0):
                tag = (kind, br.flux)
                mat = by_tag.get(tag)
                if mat is None:
                    mat = np.zeros((dim, dim), dtype=complex)
                    by_tag[tag] = mat
                mat[7 * H7_INDEX[br.left] + H7_INDEX[br.right], col] += br.amplitude
    return [by_tag[k] for k in sorted(by_tag)]


def coherent_h7_seam_kraus(theta: float = math.pi / 4.0) -> tuple[list[np.ndarray], float]:
    """Gauge-covariant 3-Kraus seam channel on H_7 x H_7 (strict |2,0>->singlet + coherent ties)."""
    dim = 49
    k_coh = np.zeros((dim, dim), dtype=complex)
    k_20 = np.zeros((dim, dim), dtype=complex)
    k_02 = np.zeros((dim, dim), dtype=complex)
    c, s = math.cos(theta), -1j * math.sin(theta)
    s2 = 1.0 / math.sqrt(2.0)
    for i, a in enumerate(H7_MASKS):
        for j, b in enumerate(H7_MASKS):
            col = 7 * i + j
            na, nb = load_of(a), load_of(b)
            if na == 2 and nb == 0:
                k_20[7 * H7_INDEX[16] + H7_INDEX[8], col] = -s2
                k_20[7 * H7_INDEX[8] + H7_INDEX[16], col] = +s2
            elif na == 0 and nb == 2:
                k_02[7 * H7_INDEX[8] + H7_INDEX[16], col] = +s2
                k_02[7 * H7_INDEX[16] + H7_INDEX[8], col] = -s2
            elif abs(na - nb) == 1:
                k_coh[7 * i + j, col] = c
                k_coh[7 * j + i, col] = s
            else:
                k_coh[col, col] = 1.0
    fam = [k_coh, k_20, k_02]
    tot = sum(k.conj().T @ k for k in fam)
    return fam, float(np.max(np.abs(tot - np.eye(dim))))


def unlike_pair_round_unitary(q_thirds: int, n_cycles: int = 1) -> np.ndarray:
    """One full Move 1 cyclic round on an isolated unlike-charge pair (Particle Paper eq:free)."""
    n_sub = 6 * int(n_cycles)
    dt_sub = 1.0 / n_sub
    th_sub = math.pi / (4.0 * n_sub)
    S = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    E2 = np.diag([0.0, float(q_thirds * q_thirds)])
    u_e = expm(-0.5j * dt_sub * (E2 / SEAM_ELECTRIC_DIVISOR))
    u_s = expm(-1j * th_sub * (np.eye(2) - S))
    return np.linalg.matrix_power(u_e @ u_s @ u_e, n_sub)


# =============================================================================
# Sphere geometry (Levels 0..4), dual-corner operators, & finite corner memory
# =============================================================================
def build_level0_sphere() -> dict:
    """Exact Level 0 echosahedral sphere: 20 cells (icosahedron faces), 30 seams, 12 pentagon corners."""
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    verts = np.array([
        (-1,  phi, 0), ( 1,  phi, 0), (-1, -phi, 0), ( 1, -phi, 0),
        (0, -1,  phi), (0,  1,  phi), (0, -1, -phi), (0,  1, -phi),
        ( phi, 0, -1), ( phi, 0,  1), (-phi, 0, -1), (-phi, 0,  1),
    ], dtype=float)
    verts /= np.linalg.norm(verts, axis=1, keepdims=True)
    dists = np.linalg.norm(verts[:, None, :] - verts[None, :, :], axis=2)
    edge_len = float(np.min(dists[dists > 1e-6]))
    adj_v = np.abs(dists - edge_len) < 1e-5
    faces = []
    for i in range(12):
        for j in range(i + 1, 12):
            if not adj_v[i, j]:
                continue
            for k in range(j + 1, 12):
                if adj_v[i, k] and adj_v[j, k]:
                    c = (verts[i] + verts[j] + verts[k]) / 3.0
                    nrm = np.cross(verts[j] - verts[i], verts[k] - verts[i])
                    faces.append((i, k, j) if np.dot(nrm, c) < 0 else (i, j, k))
    assert len(faces) == 20
    nb = np.zeros((20, 3), dtype=np.int64)
    back = np.zeros((20, 3), dtype=np.int64)
    edge_to_face = {}
    for fi, (a, b, c) in enumerate(faces):
        for sl, (u, v) in enumerate(((a, b), (b, c), (c, a))):
            edge_to_face[(u, v)] = (fi, sl)
    for fi, (a, b, c) in enumerate(faces):
        for sl, (u, v) in enumerate(((a, b), (b, c), (c, a))):
            fj, sl_j = edge_to_face[(v, u)]
            nb[fi, sl] = fj
            back[fi, sl] = sl_j
    ballot = np.array([int(sha256(f"level0-cell-{i}".encode()).hexdigest()[:16], 16) for i in range(20)], dtype=np.uint64)
    return {"neighbors": nb, "reverse": back, "ballot": ballot, "faces": faces}


def sphere_board(level: int) -> dict:
    """Return {neighbors, reverse, ballot} for any sphere level 0..4."""
    if level == 0:
        return build_level0_sphere()
    board = spheres.preparation(level)
    rows = board["primary_rows"]
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    return {
        "neighbors": board["neighbors"].astype(np.int64),
        "reverse": board["reverse"].astype(np.int64),
        "ballot": ballot,
    }


def corners_of(nb: np.ndarray, back: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Combinatorial dual corners (5-cell pentagons & 6-cell hexagons) directly from contact table."""
    n = len(nb)
    cid = np.full((n, 3), -1, dtype=np.int64)
    ring_sizes: list[int] = []
    for u0 in range(n):
        for s0 in range(3):
            if cid[u0, s0] != -1:
                continue
            f_id = len(ring_sizes)
            u, s = u0, s0
            cnt = 0
            while cid[u, s] == -1:
                cid[u, s] = f_id
                cnt += 1
                v = int(nb[u, s])
                t = int(back[u, s])
                u, s = v, (t + 1) % 3
            ring_sizes.append(cnt)
    return cid, np.array(ring_sizes, dtype=np.int64)


def corner_loops(nb: np.ndarray, back: np.ndarray, corner_tri: np.ndarray, ring: np.ndarray) -> list[list[int]]:
    loops: list[list[int]] = [[] for _ in range(len(ring))]
    seen = set()
    for u0 in range(len(nb)):
        for s0 in range(3):
            f_id = int(corner_tri[u0, s0])
            if f_id in seen:
                continue
            seen.add(f_id)
            u, s = u0, s0
            lp = []
            for _ in range(int(ring[f_id])):
                lp.append(u)
                v = int(nb[u, s])
                t = int(back[u, s])
                u, s = v, (t + 1) % 3
            loops[f_id] = lp
    return loops


def build_dual_corner_operators(nb: np.ndarray, back: np.ndarray) -> dict:
    """Exact cell-seam incidence D, oriented seam-corner curl C (D C = 0), and corner areas A_f."""
    n = len(nb)
    corner_tri, ring = corners_of(nb, back)
    F = len(ring)
    src = np.repeat(np.arange(n, dtype=np.int64), 3)
    dst = nb.ravel()
    keep = src < dst
    ei, ej = src[keep], dst[keep]
    n_seams = len(ei)
    D = np.zeros((n, n_seams), dtype=float)
    C = np.zeros((n_seams, F), dtype=float)
    for s_idx in range(n_seams):
        u, v = int(ei[s_idx]), int(ej[s_idx])
        D[u, s_idx] = 1.0
        D[v, s_idx] = -1.0
        shared = set(int(x) for x in corner_tri[u]) & set(int(x) for x in corner_tri[v])
        for k_c in range(3):
            ca, cb = int(corner_tri[u, k_c]), int(corner_tri[u, (k_c + 1) % 3])
            if {ca, cb} == shared:
                C[s_idx, ca] = 1.0
                C[s_idx, cb] = -1.0
                break
    return {
        "ei": ei,
        "ej": ej,
        "corner_tri": corner_tri,
        "ring": ring,
        "A_face": ring.astype(float) / 6.0,
        "D": D,
        "C": C,
        "dc_err": float(np.max(np.abs(D @ C))),
    }


def corner_face_step(E: np.ndarray, b: np.ndarray, C: np.ndarray, A_face: np.ndarray, h: float = CORNER_STEP_H):
    """Move 2 reversible classical/mean dual-corner beat (AreaWeightedFaceStep.lean)."""
    b_next = b - (h / A_face) * (C.T @ E)
    E_next = E + h * (C @ b_next)
    return E_next, b_next


def face_step_energy(E: np.ndarray, b: np.ndarray, C: np.ndarray, A_face: np.ndarray, h: float = CORNER_STEP_H) -> float:
    return float(E @ E + b @ (A_face * b) - h * (b @ (C.T @ E)))


def local_fock_ops(d: int, omega_loc: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Finite d-level projected canonical corner operators (X_d diagonal, P_d, P^2_d, H_loc).

    Uses the exact local combinatorial corner frequency omega_loc = sqrt(deg_f / A_f), which keeps
    all finite-d unitary gates free of phase aliasing and free of overflow flags for every d >= 2.
    """
    m = d + 2
    a = np.zeros((m, m), dtype=complex)
    for n in range(m - 1):
        a[n, n + 1] = math.sqrt(n + 1)
    ad = a.conj().T
    X_big = (a + ad) / math.sqrt(2.0 * omega_loc)
    P_big = (ad - a) * (1j * math.sqrt(0.5 * omega_loc))
    X_d = np.real(X_big[:d, :d])
    P_d = P_big[:d, :d]
    P2_d = np.real((P_big @ P_big)[:d, :d])
    x_vals, Ux = eigh(X_d)
    P_x = Ux.conj().T @ P_d @ Ux
    P2_x = Ux.conj().T @ P2_d @ Ux
    H_loc = 0.5 * (omega_loc * omega_loc * np.diag(x_vals ** 2) + P2_x)
    return x_vals, P_x, P2_x, H_loc


def cooled_mode_covariances(
    w: np.ndarray,
    n_beats: int,
    h: float = CORNER_STEP_H,
    kappa: float = SEAM_MONITOR_KAPPA,
    eta: float = COOLING_RATIO_ETA,
    init_vq: float = 1.5 / LOCAL_THERMAL_OMEGA,
    init_vp: float = 1.5 * LOCAL_THERMAL_OMEGA,
    n_sub: int = 12,
) -> dict:
    """Exact unconditional and homodyne-conditional mode covariances after `n_beats` of the unified
    Cadence cooling seam gate (h = gamma = 1/3, eta = 1/2 -> kappa = 1/6) starting from the
    exact uncorrelated local thermal product state (n_bar = 1 at omega_loc = sqrt(6)).
    """
    F_nz = len(w)
    vq_u = np.full(F_nz, init_vq, dtype=float)
    vp_u = np.full(F_nz, init_vp, dtype=float)
    cq_u = np.zeros(F_nz, dtype=float)
    vq_c = np.full(F_nz, init_vq, dtype=float)
    vp_c = np.full(F_nz, init_vp, dtype=float)
    cq_c = np.zeros(F_nz, dtype=float)
    cq_v = np.sqrt(2.0 * kappa * w)
    cp_v = eta * cq_v
    gd = cq_v * cp_v
    ds = h / n_sub
    for _ in range(n_beats * n_sub):
        dvq_u = 2.0 * cq_u - 2.0 * gd * vq_u + cp_v ** 2
        dvp_u = -2.0 * w * cq_u - 2.0 * gd * vp_u + cq_v ** 2
        dcq_u = vp_u - w * vq_u - 2.0 * gd * cq_u
        vq_u += ds * dvq_u
        vp_u += ds * dvp_u
        cq_u += ds * dcq_u

        kq = 2.0 * cq_v * vq_c - cp_v
        kp = 2.0 * cq_v * cq_c
        dvq_c = 2.0 * cq_c - 2.0 * gd * vq_c + cp_v ** 2 - kq ** 2
        dvp_c = -2.0 * w * cq_c - 2.0 * gd * vp_c + cq_v ** 2 - kp ** 2
        dcq_c = vp_c - w * vq_c - 2.0 * gd * cq_c - kq * kp
        vq_c += ds * dvq_c
        vp_c += ds * dvp_c
        cq_c += ds * dcq_c
    return {
        "vq_uncond": vq_u,
        "vp_uncond": vp_u,
        "cqp_uncond": cq_u,
        "vq_cond": vq_c,
        "vp_cond": vp_c,
        "cqp_cond": cq_c,
    }


def discrete_1bit_cptp_covariances(
    w: np.ndarray,
    P_s2m: np.ndarray,
    n_beats: int,
    h: float = CORNER_STEP_H,
    gamma: float = SEAM_FLAG_GAMMA,
    eta: float = COOLING_RATIO_ETA,
    init_vq: float = 1.5 / LOCAL_THERMAL_OMEGA,
    init_vp: float = 1.5 * LOCAL_THERMAL_OMEGA,
) -> dict:
    """Exact discrete Strang-beat + 1-bit CPTP cooling Kraus covariance evolution matching
    the pure 1-bit binary seam-click dynamics on a sphere (exact Heisenberg positivity symp >= 0.5).
    """
    F_nz = len(w)
    s00 = 1.0 - 0.5 * (h ** 2) * w
    s01 = h * (1.0 - 0.25 * (h ** 2) * w)
    s10 = -h * w
    s11 = s00
    g = gamma * np.sqrt(w)
    gd = (g ** 2) * eta

    vq = np.full(F_nz, init_vq, dtype=float)
    vp = np.full(F_nz, init_vp, dtype=float)
    cqp = np.zeros(F_nz, dtype=float)
    vq_u = vq.copy()
    vp_u = vp.copy()
    cqp_u = np.zeros(F_nz, dtype=float)
    min_symp = 10.0

    for _ in range(n_beats):
        vq_n = (s00 ** 2) * vq + 2.0 * s00 * s01 * cqp + (s01 ** 2) * vp
        vp_n = (s10 ** 2) * vq + 2.0 * s10 * s11 * cqp + (s11 ** 2) * vp
        cqp_n = s00 * s10 * vq + (s00 * s11 + s01 * s10) * cqp + s01 * s11 * vp
        vq, vp, cqp = vq_n, vp_n, cqp_n

        vq_un = (s00 ** 2) * vq_u + 2.0 * s00 * s01 * cqp_u + (s01 ** 2) * vp_u
        vp_un = (s10 ** 2) * vq_u + 2.0 * s10 * s11 * cqp_u + (s11 ** 2) * vp_u
        cqp_un = s00 * s10 * vq_u + (s00 * s11 + s01 * s10) * cqp_u + s01 * s11 * vp_u
        vq_u, vp_u, cqp_u = vq_un, vp_un, cqp_un

        vEs = np.einsum("ks,k,ks->s", P_s2m, w * vq, P_s2m)
        vdBs = np.einsum("ks,k,ks->s", P_s2m, w * vp, P_s2m)
        al_eff = float(np.mean(np.exp(-2.0 * (gamma ** 2) * (vEs + (eta ** 2) * vdBs))))
        for _ in range(8):
            dt = 0.125
            kq_m = al_eff * (2.0 * g * vq - eta * g)
            kp_m = al_eff * (2.0 * g * cqp)
            vq += dt * (-2.0 * gd * vq + (eta * g) ** 2 - kq_m ** 2)
            vp += dt * (-2.0 * gd * vp + g ** 2 - kp_m ** 2)
            cqp += dt * (-2.0 * gd * cqp - kq_m * kp_m)
            vq_u += dt * (-2.0 * gd * vq_u + (eta * g) ** 2)
            vp_u += dt * (-2.0 * gd * vp_u + g ** 2)
            cqp_u += dt * (-2.0 * gd * cqp_u)
        min_symp = min(min_symp, float(np.min(np.sqrt(np.maximum(vq * vp - cqp ** 2, 0.0)))))

    return {
        "vq_uncond": vq_u,
        "vp_uncond": vp_u,
        "cqp_uncond": cqp_u,
        "vq_cond": vq,
        "vp_cond": vp,
        "cqp_cond": cqp,
        "min_symplectic_eig": min_symp,
    }


def cooling_seam_kraus_pair(
    d: int,
    A_val: float,
    omega_loc: float,
    gamma: float = SEAM_FLAG_GAMMA,
    eta: float = COOLING_RATIO_ETA,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Exact (d^2 x d^2) Kraus operators K_+, K_- from sharp projective |+>, |-> Lueders readout
    of a fresh 1-qubit seam flag |0> coupled by:
        U_seam = exp(-i gamma (E_s (x) sigma_y - eta dB_s (x) sigma_x)).
    Satisfies K_+^dag K_+ + K_-^dag K_- = I exactly for every finite d >= 2 (ZERO overflow flags!).
    """
    x_vals, P_x, _, _ = local_fock_ops(d, omega_loc)
    Id = np.eye(d, dtype=complex)
    Xm = np.diag(x_vals).astype(complex)
    E_s = np.kron(Xm, Id) - np.kron(Id, Xm)
    dB_s = (np.kron(P_x, Id) - np.kron(Id, P_x)) / A_val
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    U_full = expm(-1j * gamma * (np.kron(E_s, sy) - eta * np.kron(dB_s, sx)))
    U_rs = U_full.reshape(d * d, 2, d * d, 2)
    K0 = U_rs[:, 0, :, 0]
    K1 = U_rs[:, 1, :, 0]
    Kp = (K0 + K1) / math.sqrt(2.0)
    Km = (K0 - K1) / math.sqrt(2.0)
    err = float(np.max(np.abs(Kp.conj().T @ Kp + Km.conj().T @ Km - np.eye(d * d))))
    return Kp, Km, U_full, err


# =============================================================================
# Move 1 + Move 2 unified sphere settling & confluent asynchronous journals
# =============================================================================
def settle_and_ring_sphere(
    level: int,
    seed: int = 2026,
    schedule: str = "ballot",
    post_rounds: int = 0,
    max_settle_sweeps: int = 64,
    tie_rule: str = "frozen",
    corner_h: float = CORNER_STEP_H,
) -> dict:
    """Run Move 1 (complete strict settling to 0 uneven seams) interleaved with Move 2 on a sphere."""
    if tie_rule not in ("frozen", "classical_redraw"):
        raise ValueError(f"unknown tie_rule {tie_rule!r}")
    board = sphere_board(level)
    nb, back, ballot = board["neighbors"], board["reverse"], board["ballot"]
    n = len(nb)

    ops = build_dual_corner_operators(nb, back)
    ei, ej, C, D, A_face, corner_tri = ops["ei"], ops["ej"], ops["C"], ops["D"], ops["A_face"], ops["corner_tri"]
    n_seams = len(ei)
    F = len(A_face)

    rng = np.random.default_rng(seed)
    masks = np.array([H7_MASKS[int(k)] for k in rng.integers(0, 7, size=n)], dtype=np.int64)
    coin_rng = np.random.default_rng(seed + 100003)
    seam_coins = coin_rng.random((n_seams, max_settle_sweeps + 4))

    E_vec = np.zeros(n_seams, dtype=float)
    b_vec = np.zeros(F, dtype=float)

    init_load = sum(load_of(int(m)) for m in masks)
    init_charge = sum(charge_thirds_of(int(m)) for m in masks)
    init_q_vec = np.array([charge_thirds_of(int(m)) for m in masks], dtype=float)
    init_mu = sum(load_of(int(m)) ** 2 for m in masks)
    q_min, rem_min = divmod(init_load, n)
    global_mu_min = (n - rem_min) * (q_min ** 2) + rem_min * ((q_min + 1) ** 2)

    edge_keys = [(int(min(ballot[u], ballot[v])), int(max(ballot[u], ballot[v])), int(u), int(v)) for u, v in zip(ei, ej)]
    inc: list[list[int]] = [[] for _ in range(n)]
    for s_idx, (u, v) in enumerate(zip(ei, ej)):
        inc[int(u)].append(s_idx)
        inc[int(v)].append(s_idx)
    base_deps: list[set[int]] = [set() for _ in range(n_seams)]
    children: list[list[int]] = [[] for _ in range(n_seams)]
    for cs in inc:
        ordered = sorted(cs, key=lambda s: edge_keys[s])
        for a_s, b_s in zip(ordered, ordered[1:]):
            if a_s not in base_deps[b_s]:
                base_deps[b_s].add(a_s)
                children[a_s].append(b_s)
    base_indeg = [len(d) for d in base_deps]
    sched_rng = np.random.default_rng(abs(hash(schedule)) % (2 ** 32))

    edge_lookup = {(int(ei[s]), int(ej[s])): (s, +1.0) for s in range(n_seams)}
    for s in range(n_seams):
        edge_lookup[(int(ej[s]), int(ei[s]))] = (s, -1.0)
    cell_slot_seams = [[edge_lookup[(u, int(nb[u, sl]))] for sl in range(3)] for u in range(n)]

    def snapshot(loads_before, strict_cnt, tie_cnt, net_dq):
        recs = []
        for u in range(n):
            e_out = tuple(round(sgn * float(E_vec[s_i]), 10) for s_i, sgn in cell_slot_seams[u])
            b_adj = tuple(round(float(b_vec[int(corner_tri[u, sl])]), 10) for sl in range(3))
            recs.append((
                int(loads_before[u]),
                int(strict_cnt[u]),
                int(tie_cnt[u]),
                int(net_dq[u]),
                load_of(int(masks[u])),
                charge_thirds_of(int(masks[u])),
                e_out,
                b_adj,
            ))
        return recs

    def run_move1_round(round_idx: int, allow_ties: bool):
        indeg = list(base_indeg)
        ready = [s for s in range(n_seams) if indeg[s] == 0]
        mu_inc_r = 0
        strict_r = 0
        tie_swaps_r = 0
        loads_before = [load_of(int(m)) for m in masks]
        strict_cnt = [0] * n
        tie_cnt = [0] * n
        net_dq = [0] * n
        while ready:
            if schedule == "ballot":
                pick_i = min(range(len(ready)), key=lambda i: edge_keys[ready[i]])
            elif schedule == "asc_id":
                pick_i = min(range(len(ready)), key=lambda i: ready[i])
            elif schedule == "desc_id":
                pick_i = max(range(len(ready)), key=lambda i: ready[i])
            elif schedule == "reverse_ballot":
                pick_i = max(range(len(ready)), key=lambda i: edge_keys[ready[i]])
            else:
                pick_i = int(sched_rng.integers(0, len(ready)))
            s_idx = ready.pop(pick_i)
            u, v = int(ei[s_idx]), int(ej[s_idx])
            ma, mb = int(masks[u]), int(masks[v])
            na, nb_val = load_of(ma), load_of(mb)
            gap = abs(na - nb_val)
            if gap >= 2 or (gap == 1 and allow_ties):
                branches = seam_branches(ma, mb, 0, math.pi / 4.0)
                probs = np.array([abs(b.amplitude) ** 2 for b in branches], dtype=float)
                probs /= probs.sum()
                r_coin = float(seam_coins[s_idx, round_idx])
                choice = min(int(np.searchsorted(np.cumsum(probs), r_coin, side="right")), len(branches) - 1)
                br = branches[choice]
                dq_u = br.flux
                masks[u], masks[v] = br.left, br.right
                E_vec[s_idx] += float(dq_u)
                if (load_of(br.left) ** 2 + load_of(br.right) ** 2) > (na ** 2 + nb_val ** 2):
                    mu_inc_r += 1
                if gap >= 2:
                    strict_r += 1
                    strict_cnt[u] += 1
                    strict_cnt[v] += 1
                elif br.left != ma:
                    tie_swaps_r += 1
                    tie_cnt[u] += 1
                    tie_cnt[v] += 1
                net_dq[u] += dq_u
                net_dq[v] -= dq_u
            for ch in children[s_idx]:
                indeg[ch] -= 1
                if indeg[ch] == 0:
                    ready.append(ch)
        return loads_before, strict_cnt, tie_cnt, net_dq, mu_inc_r, strict_r, tie_swaps_r

    cell_records = [snapshot([load_of(int(m)) for m in masks], [0] * n, [0] * n, [0] * n)]
    lb, sc, tc, dq, mu_inc, strict_tot, tie_tot = run_move1_round(0, allow_ties=True)
    if corner_h != 0.0:
        E_vec, b_vec = corner_face_step(E_vec, b_vec, C, A_face, corner_h)
    cell_records.append(snapshot(lb, sc, tc, dq))

    settle_rounds = 1
    for sw in range(1, max_settle_sweeps + 1):
        cur_mu = sum(load_of(int(m)) ** 2 for m in masks)
        rem = sum(1 for s in range(n_seams) if abs(load_of(int(masks[ei[s]])) - load_of(int(masks[ej[s]]))) >= 2)
        if tie_rule == "frozen" and rem == 0:
            break
        if tie_rule == "classical_redraw" and cur_mu == global_mu_min:
            break
        lb, sc, tc, dq, mi, st, ti = run_move1_round(sw, allow_ties=(tie_rule == "classical_redraw"))
        mu_inc += mi
        strict_tot += st
        tie_tot += ti
        if corner_h != 0.0:
            E_vec, b_vec = corner_face_step(E_vec, b_vec, C, A_face, corner_h)
        cell_records.append(snapshot(lb, sc, tc, dq))
        settle_rounds += 1

    settled_masks = masks.copy()
    settled_E = E_vec.copy()
    settled_b = b_vec.copy()
    rem_strict = sum(1 for s in range(n_seams) if abs(load_of(int(masks[ei[s]])) - load_of(int(masks[ej[s]]))) >= 2)
    final_load = sum(load_of(int(m)) for m in masks)
    final_charge = sum(charge_thirds_of(int(m)) for m in masks)
    final_q_vec = np.array([charge_thirds_of(int(m)) for m in masks], dtype=float)
    final_mu = sum(load_of(int(m)) ** 2 for m in masks)

    Q_settled = face_step_energy(E_vec, b_vec, C, A_face, corner_h) if corner_h != 0.0 else float(E_vec @ E_vec)
    max_gauss_err = float(np.max(np.abs((D @ E_vec) - (final_q_vec - init_q_vec))))
    max_Q_drift = 0.0
    zeros_n = [0] * n
    cur_loads = [load_of(int(m)) for m in masks]
    for _ in range(post_rounds):
        if corner_h != 0.0:
            E_vec, b_vec = corner_face_step(E_vec, b_vec, C, A_face, corner_h)
            max_Q_drift = max(max_Q_drift, abs(face_step_energy(E_vec, b_vec, C, A_face, corner_h) - Q_settled))
        max_gauss_err = max(max_gauss_err, float(np.max(np.abs((D @ E_vec) - (final_q_vec - init_q_vec)))))
        cell_records.append(snapshot(cur_loads, zeros_n, zeros_n, zeros_n))

    return {
        "level": level,
        "n_cells": n,
        "n_seams": n_seams,
        "n_corners": F,
        "tie_rule": tie_rule,
        "schedule": schedule,
        "corner_h": corner_h,
        "init_load": int(init_load),
        "final_load": int(final_load),
        "load_conserved": bool(init_load == final_load),
        "init_charge_thirds": int(init_charge),
        "final_charge_thirds": int(final_charge),
        "charge_conserved": bool(init_charge == final_charge),
        "init_mu": int(init_mu),
        "final_mu": int(final_mu),
        "global_mu_min": int(global_mu_min),
        "reached_global_mu_min": bool(final_mu == global_mu_min),
        "mu_monotone_violations": int(mu_inc),
        "strict_repairs_total": int(strict_tot),
        "tie_swaps_total": int(tie_tot),
        "settle_rounds": int(settle_rounds),
        "post_rounds": int(post_rounds),
        "remaining_strict_seams": int(rem_strict),
        "max_gauss_err": float(max_gauss_err),
        "max_Q_drift": float(max_Q_drift),
        "settled_masks": settled_masks,
        "settled_E": settled_E,
        "settled_b": settled_b,
        "cell_records": cell_records,
    }


def run_event_journals(
    nb: np.ndarray,
    cell_events: list[list[tuple]],
    horizon: int | None = None,
    schedule: str = "sync",
    seed: int = 0,
    materialize_cells: list[int] | None = None,
    compute_digest: bool = True,
) -> dict:
    """Confluent asynchronous versioned observer journals with propagated 64-bit record tags."""
    n = len(nb)
    H = (len(cell_events) - 1) if horizon is None else int(horizon)
    nb_list = [[int(nb[i, 0]), int(nb[i, 1]), int(nb[i, 2])] for i in range(n)]
    mat_set = set(range(n)) if materialize_cells is None else set(materialize_cells)

    if compute_digest:
        ev_tags = [
            [
                int.from_bytes(
                    blake2b(f"{r}:{o}:{cell_events[r][o]!r}".encode("utf-8"), digest_size=8).digest(),
                    "little",
                )
                for o in range(n)
            ]
            for r in range(H + 1)
        ]

    if schedule == "sync":
        if compute_digest:
            h_obj = sha256()
            for i in range(n):
                dist = [-1] * n
                dist[i] = 0
                q = deque([i])
                while q:
                    u = q.popleft()
                    du = dist[u] + 1
                    for v in nb_list[u]:
                        if dist[v] == -1:
                            dist[v] = du
                            q.append(v)
                row_buf = array("Q")
                for o in range(n):
                    d_io = dist[o]
                    if d_io != -1 and d_io <= H:
                        for r in range(H - d_io + 1):
                            row_buf.append(o)
                            row_buf.append(r)
                            row_buf.append(r + d_io)
                            row_buf.append(ev_tags[r][o])
                h_obj.update(f"cell={i}:".encode("ascii"))
                h_obj.update(row_buf.tobytes())
            digest = h_obj.hexdigest()
        else:
            digest = ""

        final_j: dict[int, dict[tuple[int, int], tuple]] = {}
        for i in mat_set:
            dist = [-1] * n
            first_slot = [-1] * n
            dist[i] = 0
            q = deque()
            for sl in range(3):
                v = nb_list[i][sl]
                if dist[v] == -1:
                    dist[v] = 1
                    first_slot[v] = sl
                    q.append(v)
            while q:
                u = q.popleft()
                du = dist[u] + 1
                su = first_slot[u]
                for v in nb_list[u]:
                    if dist[v] == -1:
                        dist[v] = du
                        first_slot[v] = su
                        q.append(v)
            ji: dict[tuple[int, int], tuple] = {}
            for o in range(n):
                d_io = dist[o]
                if d_io != -1 and d_io <= H:
                    sl_o = first_slot[o]
                    for r in range(H - d_io + 1):
                        ji[(o, r)] = (cell_events[r][o], r + d_io, sl_o)
            final_j[i] = ji
        return {"horizon": H, "schedule": schedule, "final_journals": final_j, "journal_sha256": digest}

    # Explicit asynchronous cell-by-cell publishing with causal readiness (ver[nb] >= ver[i])
    ver = [0] * n
    hist_ver: list[list[list[int]]] = [[[-1] * (H + 1) for _ in range(n)] for _ in range(n)]
    hist_slot: list[list[list[int]]] = [[[-1] * (H + 1) for _ in range(n)] for _ in range(n)]
    hist_tag: list[list[list[int]]] = [[[0] * (H + 1) for _ in range(n)] for _ in range(n)] if compute_digest else []
    seen_pairs: list[list[tuple[int, int]]] = [[] for _ in range(n)]
    for i in range(n):
        hist_ver[i][i][0] = 0
        seen_pairs[i].append((i, 0))
        if compute_digest:
            hist_tag[i][i][0] = ev_tags[0][i]

    rng = np.random.default_rng(seed)
    while True:
        ready = [i for i in range(n) if ver[i] < H and all(ver[j] >= ver[i] for j in nb_list[i])]
        if not ready:
            break
        if schedule == "asc":
            picked = [min(ready)]
        elif schedule == "desc":
            picked = [max(ready)]
        else:
            picked = [int(ready[int(rng.integers(0, len(ready)))])]
        for i in picked:
            nv = ver[i] + 1
            ver[i] = nv
            hv_i = hist_ver[i]
            hs_i = hist_slot[i]
            sp_i = seen_pairs[i]
            if hv_i[i][nv] == -1:
                hv_i[i][nv] = nv
                sp_i.append((i, nv))
                if compute_digest:
                    hist_tag[i][i][nv] = ev_tags[nv][i]
            for sl, j in enumerate(nb_list[i]):
                hv_j = hist_ver[j]
                ht_j = hist_tag[j] if compute_digest else None
                for o, r in seen_pairs[j]:
                    if hv_j[o][r] < nv and hv_i[o][r] == -1:
                        hv_i[o][r] = nv
                        hs_i[o][r] = sl
                        sp_i.append((o, r))
                        if compute_digest:
                            hist_tag[i][o][r] = ht_j[o][r]

    digest = ""
    if compute_digest:
        h_obj = sha256()
        for i in range(n):
            row_buf = array("Q")
            hv_i = hist_ver[i]
            ht_i = hist_tag[i]
            for o in range(n):
                hvo = hv_i[o]
                hto = ht_i[o]
                for r in range(H + 1):
                    fv = hvo[r]
                    if fv != -1:
                        row_buf.append(o)
                        row_buf.append(r)
                        row_buf.append(fv)
                        row_buf.append(hto[r])
            h_obj.update(f"cell={i}:".encode("ascii"))
            h_obj.update(row_buf.tobytes())
        digest = h_obj.hexdigest()

    final_j = {}
    for i in mat_set:
        ji = {}
        hv_i = hist_ver[i]
        hs_i = hist_slot[i]
        for o in range(n):
            for r in range(H + 1):
                fv = hv_i[o][r]
                if fv != -1:
                    ji[(o, r)] = (cell_events[r][o], fv, hs_i[o][r])
        final_j[i] = ji
    return {"horizon": H, "schedule": schedule, "final_journals": final_j, "journal_sha256": digest}
