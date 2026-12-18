r"""Core executable specification of the Phase Ledger Law.

One local repair law on the complete 20 * 4^L echosahedral sphere unifies settling,
repair-event observer journals, 2+1D Dirac + Maxwell quantum field dynamics, 3+1D
holographic bulk decoding, and intrinsic operational rulers/clocks:

1. Local two-cell seam channel E_e (on five-mode CAR exterior cells Lambda^*(C^3 (+) C^2),
   restricting isometrically to the seven-stock register H_7 and the 2-mode weak-load sector):
   - Strict unevenness (|n_u - n_v| >= 2): dissipative load-evening transfer strictly lowering
     mu = sum_x n_x^2 by 2*(|n_u - n_v| - 1) >= 2, conserving load and electric charge,
     shifting seam flux E_e -> E_e + Delta q_e, and logging the strict repair event.
   - Odd ties (|n_u - n_v| == 1): coherent unitary fair exchange
       U_e(theta_half) = cos(theta_half) I - i sin(theta_half) SWAP_gauge,
     with theta_half = pi / 24 for six visits in the cyclic round, or pi / 8 for two visits in
     the single-sweep comparison. Both give U_e(pi/4) on an isolated free seam (50/50 when read, unitary
     when unmonitored, shifting seam flux unitarily on the joint matter-link space).
   - Equal loads (n_u == n_v): exact identity.

2. Local dual-corner circulation step U_f (on every 5- and 6-cell corner ring f):
   - Linearized / Abelian form (AreaWeightedFaceStep.lean, h = 1/3 < 2/3):
       b'_f = b_f - (h / A_f) (C^T E)_f,   E'_s = E_s + h (C b')_s,
     preserving exact cell Gauss balance (D E)_u - q_u = const (D C = 0) and positive energy Q(E, b),
     so E_s propagates ballistically (RMS ~ rounds^1) rather than freezing where charges rest.
   - Compact quantum U(1) form on dual plaquettes (exact 1,260-dim coupled pentagon):
     exp(-i theta_half [(g_0^2/2) sum E_s^2 - (1/g_0^2) sum cos(Phi_f)]) at unified g_0 = 1,
     e = sqrt(3/8) g_0.

3. Versioned repair-event observer journals (RepairEventJournal.lean):
   - Every cell records its actual round-r repair/click events into its version-r journal and
     merges unseen (origin, round) entries from its three neighbours' version-(r - 1) journals,
     satisfying (origin, r) in J_i(R) <=> r + d(i, origin) <= R with exact schedule confluence.

No separate Phase-2 Hamiltonian, no Voronoi circumcenter embedding, no added C^2_spin,
no Spin(2) spin connection, no Wilson parameter r, and no quenched 15/16 seam punctures
enter the law.
"""
from __future__ import annotations

from array import array
import hashlib
import math
from collections import defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from operator import index

import numpy as np

from model.candidate_laws.reciprocal_seam_v5 import spheres
from model.executable_model.carrier import CELL_SEAMS

# Frozen dimensionless law constants (zero masses, mixing angles, or geometry inputs).
TIE_SUB_ANGLE = math.pi / 24.0      # 3 cyclic symmetric seam orderings (6 half-steps) -> exact U_e(pi/4) = 50/50 fair tie.
TIE_HALF_ANGLE = math.pi / 8.0      # Single-pass symmetric half-angle (used for non-3-layer ballot control & 16-dim chain).
SEAM_ELECTRIC_DIVISOR = 108.0       # Seam electric energy denominator E_s^2 / 108 (in thirds of charge; Particle Paper eq:free).
CORNER_STEP_H = 1.0 / 3.0           # Strictly inside AreaWeightedFaceStep.lean stability bound 0 < h < 2/3.
UNIFIED_GAUGE_G0 = 1.0              # Unified bare coupling fixing e = sqrt(3/8) g_0 via Tr(T_3^2)/Tr(Q^2) = 3/8.
SIN2_THETA_W = 3.0 / 8.0
EM_COUPLING = math.sqrt(SIN2_THETA_W) * UNIFIED_GAUGE_G0
EM_PLAQUETTE_BETA = 1.0 / (EM_COUPLING ** 2)

# Five-mode CAR exterior algebra Lambda^*(C^3_color (+) C^2_weak), dim 32:
# bits 0,1,2 = color triplet (Q = +1/3 each), bit 3 = weak up (Q = 0), bit 4 = weak down (Q = -1).
MODE_CHARGE_THIRDS = (1, 1, 1, 0, -3)
EXTERIOR_DIM = 32
EXTERIOR_PAIRS = tuple(product(range(EXTERIOR_DIM), repeat=2))

# Isometric 7-stock primary subspace H_7 = Lambda^0 (+) Lambda^1 (+) Lambda^2(C^2_weak) inside Lambda^*(C^5).
H7_MASKS = (0, 1, 2, 4, 8, 16, 24)
H7_SET = frozenset(H7_MASKS)
H7_INDEX = {mask: i for i, mask in enumerate(H7_MASKS)}
STOCK_PAIRS = tuple(product(range(7), repeat=2))
WEAK_UP_MASK = 8
WEAK_DOWN_MASK = 16
WEAK_DOUBLE_MASK = 24


@dataclass(frozen=True)
class SeamBranch:
    left: int
    right: int
    flux: int
    amplitude: complex
    kind: str  # "equal", "tie", or "strict"
    tag: tuple | None = None


def load_of(mask: int) -> int:
    """Material load (occupied exterior modes, 0..5)."""
    return int(mask).bit_count()


def charge_thirds_of(mask: int) -> int:
    """Electric charge in thirds of the calibrated unit."""
    m = int(mask)
    return sum(MODE_CHARGE_THIRDS[k] for k in range(5) if (m >> k) & 1)


def flux_after(left: int, right: int, next_left: int, next_right: int, flux: int = 0) -> int:
    """Charge-conserving oriented seam flux update E' = E + q(u) - q(a)."""
    dl = charge_thirds_of(next_left) - charge_thirds_of(left)
    dr = charge_thirds_of(next_right) - charge_thirds_of(right)
    if dl + dr != 0:
        raise ValueError("Local seam write must conserve electric charge")
    return int(flux) + dl


def _car_sign(src_mask: int, dst_mask: int, bit: int) -> float:
    below_src = (src_mask & ((1 << bit) - 1)).bit_count()
    below_dst = (dst_mask & ((1 << bit) - 1)).bit_count()
    return -1.0 if ((below_src + below_dst) & 1) else 1.0


@lru_cache(maxsize=65536, typed=True)
def seam_branches(a: int, b: int, field: int = 0, theta: float = math.pi / 4.0) -> tuple[SeamBranch, ...]:
    """Unified coherent-tie + strict-repair seam amplitudes on all 32 x 32 exterior pairs.

    At `theta = pi / 4` (one symmetric round = two half-steps of `pi / 8`):
    - Equal loads (n_a == n_b): identity (amplitude 1).
    - Odd ties (|n_a - n_b| == 1): coherent unitary fair swap
        cos(theta) |a, b, E> - i sin(theta) |b, a, E + q(b) - q(a)>,
      giving exact 1/2 stay and 1/2 swap probabilities when measured, and full quantum
      coherence on the joint matter-link space when unmonitored.
    - Strict unevenness (|n_a - n_b| >= 2): dissipative CAR 1-mode load-evening transfer
      strictly reducing n_a^2 + n_b^2 by 2*(|n_a - n_b| - 1) >= 2.
    """
    a, b, field = map(index, (a, b, field))
    if not (0 <= a < EXTERIOR_DIM and 0 <= b < EXTERIOR_DIM):
        raise ValueError("Expected exterior masks in 0..31")
    na, nb = load_of(a), load_of(b)
    if na == nb:
        return (SeamBranch(a, b, field, 1.0 + 0.0j, "equal", None),)
    if abs(na - nb) == 1:
        c_amp = complex(math.cos(theta), 0.0)
        s_amp = complex(0.0, -math.sin(theta))
        return (
            SeamBranch(a, b, field, c_amp, "tie", None),
            SeamBranch(b, a, flux_after(a, b, b, a, field), s_amp, "tie", None),
        )
    if (a, b) in ((0, WEAK_DOUBLE_MASK), (WEAK_DOUBLE_MASK, 0)):
        inv_rt2 = 1.0 / math.sqrt(2.0)
        return (
            SeamBranch(
                WEAK_UP_MASK,
                WEAK_DOWN_MASK,
                flux_after(a, b, WEAK_UP_MASK, WEAK_DOWN_MASK, field),
                complex(inv_rt2, 0.0),
                "strict",
                (na, nb, "h7_singlet"),
            ),
            SeamBranch(
                WEAK_DOWN_MASK,
                WEAK_UP_MASK,
                flux_after(a, b, WEAK_DOWN_MASK, WEAK_UP_MASK, field),
                complex(-inv_rt2, 0.0),
                "strict",
                (na, nb, "h7_singlet"),
            ),
        )
    if na > nb:
        diff = a & ~b
        bits = [bit for bit in range(5) if (diff >> bit) & 1]
        norm = 1.0 / math.sqrt(len(bits))
        return tuple(
            SeamBranch(
                a ^ (1 << bit),
                b | (1 << bit),
                flux_after(a, b, a ^ (1 << bit), b | (1 << bit), field),
                complex(_car_sign(a, b, bit) * norm, 0.0),
                "strict",
                (na, nb, bit),
            )
            for bit in bits
        )
    diff = b & ~a
    bits = [bit for bit in range(5) if (diff >> bit) & 1]
    norm = 1.0 / math.sqrt(len(bits))
    return tuple(
        SeamBranch(
            a | (1 << bit),
            b ^ (1 << bit),
            flux_after(a, b, a | (1 << bit), b ^ (1 << bit), field),
            complex(_car_sign(b, a, bit) * norm, 0.0),
            "strict",
            (na, nb, bit),
        )
        for bit in bits
    )


@lru_cache(maxsize=64)
def _h7_kraus_family(field: int, theta: float = math.pi / 4.0) -> tuple[np.ndarray, ...]:
    """Complete CPTP Kraus family on the 49-dim primary register H_7 x H_7 (tracing out the outgoing link flux)."""
    # Grouping by (kind, outgoing_flux, strict_tag) preserves full coherence between |a, b> and |b, a>
    # whenever their outgoing fluxes match (all neutral ties), while tracing out the outgoing link flux
    # on charged moves yields exact CPTP completeness sum K^dag K == I_49!
    channels: dict[tuple, np.ndarray] = defaultdict(lambda: np.zeros((49, 49), dtype=complex))
    for col, (ia, ib) in enumerate(STOCK_PAIRS):
        ma, mb = H7_MASKS[ia], H7_MASKS[ib]
        for br in seam_branches(ma, mb, field, theta):
            row = 7 * H7_INDEX[br.left] + H7_INDEX[br.right]
            if br.kind == "strict":
                key = ("strict", br.tag, br.flux)
            else:
                key = ("settled", br.flux)
            channels[key][row, col] += br.amplitude
    return tuple(channels.values())


def seam_kraus(edge, contrast: float) -> tuple[np.ndarray, ...]:
    """Directed 49-dim CPTP seam write of the Phase Ledger Law (for shared carrier checks)."""
    if tuple(sorted(edge)) not in CELL_SEAMS or not float(contrast).is_integer():
        raise ValueError("Expected a directed native seam and integer oriented flux")
    return _h7_kraus_family(int(contrast), math.pi / 4.0)


def coherent_h7_seam_kraus(theta: float = math.pi / 4.0) -> tuple[list[np.ndarray], float]:
    """Minimal 3-Kraus unified CPTP channel on H_7 x H_7 (exact SU(3) x SU(2) x U(1) gauge covariance).

    Acts as U_e(theta) = cos(theta) I - i sin(theta) SWAP on odd ties (|n_a - n_b| == 1),
    identity on equal loads (n_a == n_b), and maps |2, 0> / |0, 2> to the SU(2) singlet
    (|up, down> - |down, up>) / sqrt(2).
    """
    K_eq_tie = np.zeros((49, 49), dtype=complex)
    K_s20 = np.zeros((49, 49), dtype=complex)
    K_s02 = np.zeros((49, 49), dtype=complex)
    c, s = math.cos(theta), -1j * math.sin(theta)
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for ia in range(7):
        for ib in range(7):
            col = 7 * ia + ib
            na, nb = load_of(H7_MASKS[ia]), load_of(H7_MASKS[ib])
            if (na, nb) == (2, 0):
                K_s20[7 * 4 + 5, col] = inv_rt2
                K_s20[7 * 5 + 4, col] = -inv_rt2
            elif (na, nb) == (0, 2):
                K_s02[7 * 4 + 5, col] = inv_rt2
                K_s02[7 * 5 + 4, col] = -inv_rt2
            elif abs(na - nb) == 1:
                K_eq_tie[7 * ia + ib, col] += c
                K_eq_tie[7 * ib + ia, col] += s
            else:
                K_eq_tie[col, col] = 1.0
    ops = [K_eq_tie, K_s20, K_s02]
    err = float(np.linalg.norm(sum(k.conj().T @ k for k in ops) - np.eye(49)))
    return ops, err


def exterior_seam_kraus_cptp_err(field: int = 0, theta: float = math.pi / 4.0) -> tuple[int, float]:
    """Verify exact CPTP completeness on the full 1,024-dim two-cell exterior register Lambda^*(C^5)^2."""
    from scipy.sparse import coo_matrix, eye as sp_eye

    entries: dict[tuple, tuple[list[int], list[int], list[complex]]] = {}
    for col, (a, b) in enumerate(EXTERIOR_PAIRS):
        in_h7 = a in H7_SET and b in H7_SET
        for br in seam_branches(a, b, field, theta):
            key = ("strict", in_h7, br.tag, br.flux) if br.kind == "strict" else ("settled", br.flux)
            if key not in entries:
                entries[key] = ([], [], [])
            rows, cols, vals = entries[key]
            rows.append(EXTERIOR_DIM * br.left + br.right)
            cols.append(col)
            vals.append(br.amplitude)
    ops = [coo_matrix((v, (r, c)), shape=(1024, 1024), dtype=complex).tocsr() for r, c, v in entries.values()]
    tot = sum((k.getH() @ k for k in ops[1:]), ops[0].getH() @ ops[0])
    diff = tot - sp_eye(1024, format="csr")
    err = float(np.abs(diff.data).max()) if diff.nnz else 0.0
    return len(ops), err


def unified_weak_sector_kraus(theta_half: float = TIE_HALF_ANGLE) -> tuple[list[np.ndarray], float]:
    """Exact 16x16 unified CPTP seam channel on the 2-mode weak-load sector (dim 4 per cell, loads 0, 1, 2).

    Used for exact 256-dim many-body density-matrix verification of settling -> unitary QCA transition:
    - K_0: coherent unitary U_e(theta_half) on |n_a - n_b| == 1 and identity on n_a == n_b.
    - K_s20, K_s02: dissipative strict repair mapping |2, 0> and |0, 2> to (|up, down> - |down, up>)/sqrt(2).
    """
    K0 = np.zeros((16, 16), dtype=complex)
    K_s20 = np.zeros((16, 16), dtype=complex)
    K_s02 = np.zeros((16, 16), dtype=complex)
    c, s = math.cos(theta_half), -1j * math.sin(theta_half)
    inv_rt2 = 1.0 / math.sqrt(2.0)

    for a in range(4):
        for b in range(4):
            col = 4 * a + b
            na, nb = a.bit_count(), b.bit_count()
            if (na, nb) == (2, 0):
                K_s20[4 * 1 + 2, col] = inv_rt2
                K_s20[4 * 2 + 1, col] = -inv_rt2
            elif (na, nb) == (0, 2):
                K_s02[4 * 1 + 2, col] = inv_rt2
                K_s02[4 * 2 + 1, col] = -inv_rt2
            elif abs(na - nb) == 1:
                K0[4 * a + b, col] += c
                K0[4 * b + a, col] += s
            else:
                K0[col, col] = 1.0

    tot = K0.conj().T @ K0 + K_s20.conj().T @ K_s20 + K_s02.conj().T @ K_s02
    return [K0, K_s20, K_s02], float(np.linalg.norm(tot - np.eye(16)))


# =============================================================================
# Sphere topology: dual corners, exact Tait 3-matchings, and dual-corner curl
# =============================================================================
def corners_of(nb: np.ndarray, back: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Identify the F = 10*4^L + 2 dual corners (5- and 6-cell rings) of a complete echosahedral sphere."""
    n = len(nb)
    d = np.arange(3 * n, dtype=np.int64)
    nxt = 3 * nb[d // 3, d % 3] + (back[d // 3, d % 3] + 1) % 3
    m, x = d.copy(), nxt.copy()
    for _ in range(7):
        m = np.minimum(m, x)
        x = nxt[x]
    _, corner = np.unique(m, return_inverse=True)
    ring = np.bincount(corner)
    if not (set(np.unique(ring).tolist()) <= {5, 6}):
        raise ValueError(f"Unexpected corner ring sizes: {np.unique(ring)}")
    return corner.reshape(n, 3), ring


def corner_loops(nb: np.ndarray, back: np.ndarray, corner_tri: np.ndarray, ring: np.ndarray) -> list[list[int]]:
    """Oriented cell cycles around every dual corner (5-cell pentagons and 6-cell hexagons)."""
    n = len(nb)
    F = len(ring)
    visited = np.zeros(F, dtype=bool)
    loops: list[list[int]] = [[] for _ in range(F)]
    for cell in range(n):
        for s in range(3):
            f = int(corner_tri[cell, s])
            if visited[f]:
                continue
            visited[f] = True
            cur_c, cur_s = cell, s
            seq = []
            for _ in range(int(ring[f])):
                seq.append(cur_c)
                nxt_c = int(nb[cur_c, cur_s])
                nxt_s = (int(back[cur_c, cur_s]) + 1) % 3
                cur_c, cur_s = nxt_c, nxt_s
            if cur_c != cell or cur_s != s:
                raise RuntimeError(f"Dual corner loop {f} failed to close")
            loops[f] = seq
    return loops


def tait_three_matchings(nb: np.ndarray, back: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[list[int]]]:
    """Canonical exact 3-edge-coloring (three disjoint perfect matchings) of the echosahedral sphere."""
    n = len(nb)
    corner_tri, ring = corners_of(nb, back)
    F = len(ring)
    adj_f = [set() for _ in range(F)]
    for cell in range(n):
        a, b, d = int(corner_tri[cell, 0]), int(corner_tri[cell, 1]), int(corner_tri[cell, 2])
        adj_f[a].update((b, d))
        adj_f[b].update((a, d))
        adj_f[d].update((a, b))

    deg = [len(adj_f[u]) for u in range(F)]
    removed = [False] * F
    stack: list[int] = []
    for _ in range(F):
        u = min((i for i in range(F) if not removed[i]), key=lambda i: deg[i])
        removed[u] = True
        stack.append(u)
        for v in adj_f[u]:
            if not removed[v]:
                deg[v] -= 1

    col = [-1] * F
    for u in reversed(stack):
        used = {col[v] for v in adj_f[u] if col[v] != -1}
        avail = [c for c in (0, 1, 2, 3) if c not in used]
        if avail:
            col[u] = avail[0]
            continue
        colored_nbrs = [v for v in adj_f[u] if col[v] != -1]
        for v in colored_nbrs:
            c1 = col[v]
            for c2 in range(4):
                if c2 == c1:
                    continue
                comp = {v}
                q = deque([v])
                while q:
                    x = q.popleft()
                    for y in adj_f[x]:
                        if y not in comp and col[y] in (c1, c2):
                            comp.add(y)
                            q.append(y)
                c1_nbrs = [w for w in colored_nbrs if col[w] == c1]
                c2_nbrs = [w for w in colored_nbrs if col[w] == c2]
                if all(w in comp for w in c1_nbrs) and not any(w in comp for w in c2_nbrs):
                    for x in comp:
                        col[x] = c2 if col[x] == c1 else c1
                    col[u] = c1
                    break
            if col[u] != -1:
                break
        if col[u] == -1:
            raise RuntimeError(f"Planar 4-coloring failed at corner {u}")

    src = np.repeat(np.arange(n, dtype=np.int64), 3)
    dst = nb.ravel()
    keep = src < dst
    ei, ej = src[keep], dst[keep]
    layers: list[list[int]] = [[], [], []]
    for s_idx in range(len(ei)):
        u, v = int(ei[s_idx]), int(ej[s_idx])
        f1, f2 = list(set(int(x) for x in corner_tri[u]) & set(int(x) for x in corner_tri[v]))
        layers[(col[f1] ^ col[f2]) - 1].append(s_idx)

    for c_idx in range(3):
        verts = [int(ei[s]) for s in layers[c_idx]] + [int(ej[s]) for s in layers[c_idx]]
        if len(verts) != n or len(set(verts)) != n:
            raise RuntimeError(f"Matching {c_idx} is not a perfect matching")
    return ei, ej, layers


def ballot_matchings(board: dict) -> tuple[np.ndarray, np.ndarray, list[list[int]]]:
    """Disjoint matching layers from sealed local ballot priorities (schedule-invariance control)."""
    nb = board["neighbors"].astype(np.int64)
    ballot = np.ascontiguousarray(board["primary_rows"][:, 14:22]).view("<u8").ravel()
    n = len(nb)
    src = np.repeat(np.arange(n, dtype=np.int64), 3)
    dst = nb.ravel()
    keep = src < dst
    ei, ej = src[keep], dst[keep]
    order = sorted(
        range(len(ei)),
        key=lambda s: (max(int(ballot[ei[s]]), int(ballot[ej[s]])), min(int(ballot[ei[s]]), int(ballot[ej[s]]))),
        reverse=True,
    )
    ready: dict[int, int] = {}
    layers: list[list[int]] = []
    for s_idx in order:
        a, b = int(ei[s_idx]), int(ej[s_idx])
        lay = max(ready.get(a, 0), ready.get(b, 0))
        if lay == len(layers):
            layers.append([])
        layers[lay].append(s_idx)
        ready[a] = ready[b] = lay + 1
    return ei, ej, layers


def build_dual_corner_operators(nb: np.ndarray, back: np.ndarray) -> dict:
    """Build exact cell-seam incidence D, oriented seam-corner curl C (D C = 0), and corner areas A_f."""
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
    """One reversible local dual-corner circulation step (AreaWeightedFaceStep.lean)."""
    b_next = b - (h / A_face) * (C.T @ E)
    E_next = E + h * (C @ b_next)
    return E_next, b_next


def face_step_energy(E: np.ndarray, b: np.ndarray, C: np.ndarray, A_face: np.ndarray, h: float = CORNER_STEP_H) -> float:
    """Exact conserved quadratic form Q(E, b) = E^T E + b^T A b - h b^T C^T E."""
    return float(E @ E + b @ (A_face * b) - h * (b @ (C.T @ E)))


def build_seam_qca_unitary(
    n: int,
    ei: np.ndarray,
    ej: np.ndarray,
    layers: list[list[int]],
    theta_half: float | None = None,
    u1_angles: np.ndarray | None = None,
    n_cycles: int = 1,
) -> np.ndarray:
    """Exact settled-manifold one-particle QCA unitary generated strictly by coherent fair-tie seam writes.

    For canonical 3-matching Tait layers (when `theta_half is None`), executes `n_cycles` symmetric
    cyclic permutations of the 3 matchings `(0,1,2,2,1,0) -> (1,2,0,0,2,1) -> (2,0,1,1,0,2)` at
    `theta_sub = pi / (24 * n_cycles)` so an isolated seam executes `U_e(pi / 24)^6 = U_e(pi / 4)`
    (exact 50/50 fair tie per round) while eliminating Tait-ordering anisotropy.
    For general matching counts (e.g., ballot schedule-invariance control) or explicit `theta_half`,
    executes the symmetric forward+backward pass at `theta_half`.
    """
    U = np.eye(n, dtype=complex)
    ph_all = None if u1_angles is None else np.exp(1j * u1_angles)

    if theta_half is None and len(layers) == 3:
        th = math.pi / (24.0 * int(n_cycles))
        c, s = math.cos(th), -1j * math.sin(th)
        perms = (
            (layers[0], layers[1], layers[2], layers[2], layers[1], layers[0]),
            (layers[1], layers[2], layers[0], layers[0], layers[2], layers[1]),
            (layers[2], layers[0], layers[1], layers[1], layers[0], layers[2]),
        )
        schedule_seq = [lay for _ in range(int(n_cycles)) for seq in perms for lay in seq]
    else:
        th = TIE_HALF_ANGLE if theta_half is None else float(theta_half)
        c, s = math.cos(th), -1j * math.sin(th)
        schedule_seq = list(layers) + list(reversed(layers))

    for lay in schedule_seq:
        u = ei[lay]
        v = ej[lay]
        Uu = U[u].copy()
        Uv = U[v].copy()
        if ph_all is None:
            U[u] = c * Uu + s * Uv
            U[v] = s * Uu + c * Uv
        else:
            ph = ph_all[lay]
            U[u] = c * Uu + (s * ph)[:, None] * Uv
            U[v] = (s * ph.conj())[:, None] * Uu + c * Uv
    return U


def unlike_pair_round_unitary(q_thirds: int, n_cycles: int = 1) -> np.ndarray:
    """One full cyclic Phase Ledger round on an isolated unlike-charge pair (difference q_thirds in thirds).

    Applies 6 * n_cycles symmetric Trotter micro-steps
      u_sub = exp(-i dt_sub/2 * E^2/108) exp(-i theta_sub * (I - S)) exp(-i dt_sub/2 * E^2/108)
    with dt_sub = 1/(6 * n_cycles) and theta_sub = pi/(24 * n_cycles), natively realizing
    exp(-i [(pi/4)(1 - S) + E^2/108]) (Particle Paper eq:free, thm:pair, thm:date).
    """
    from scipy.linalg import expm

    n_sub = 6 * int(n_cycles)
    dt_sub = 1.0 / n_sub
    th_sub = math.pi / (4.0 * n_sub)
    S = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    E2 = np.diag([0.0, float(q_thirds * q_thirds)])
    u_e = expm(-0.5j * dt_sub * (E2 / SEAM_ELECTRIC_DIVISOR))
    u_s = expm(-1j * th_sub * (np.eye(2) - S))
    return np.linalg.matrix_power(u_e @ u_s @ u_e, n_sub)


def build_coupled_pentagon_qca(level: int = 2, g0: float = UNIFIED_GAUGE_G0, loop_cutoff: int = 2) -> dict:
    """Exact coupled 5-cell pentagon QCA uniting coherent fair-tie matter, seam electric flux E_s,
    and dual-corner compact U(1) magnetic plaquette cos(Phi_f) at unified g_0 = 1 (e = sqrt(3/8) g_0).

    Uses strictly unweighted raw seam hopping (no Voronoi, no Spin(2), no Wilson r) on the 5 cells
    of a Level 2 pentagon at half filling (5 fermions across 10 spin/flavor modes -> 252 Fock states
    x (2*loop_cutoff + 1) loop flux states = 1,260 exact states).
    """
    board = spheres.preparation(level)
    nb = board["neighbors"].astype(np.int64)
    back = board["reverse"].astype(np.int64)
    corner_tri, ring = corners_of(nb, back)
    pent_face = next(lp for lp in corner_loops(nb, back, corner_tri, ring) if len(lp) == 5)

    n_sites = 5
    n_modes = 2 * n_sites  # 2 exterior modes per cell on the ring (e.g. weak up & down, charge Q = 0, -1 -> load 0,1,2)
    f_states = [mask for mask in range(1 << n_modes) if mask.bit_count() == n_sites]
    f_index = {m: i for i, m in enumerate(f_states)}
    n_f = len(f_states)
    loop_vals = list(range(-loop_cutoff, loop_cutoff + 1))
    n_loop = len(loop_vals)
    dim = n_f * n_loop

    site_occ = np.zeros((n_f, n_sites), dtype=int)
    q_tree = np.zeros((n_f, n_sites), dtype=float)
    for fi, mask in enumerate(f_states):
        cum = 0
        for s in range(n_sites):
            occ = ((mask >> (2 * s)) & 1) + ((mask >> (2 * s + 1)) & 1)
            site_occ[fi, s] = occ
            cum += occ - 1
            if s < n_sites - 1:
                q_tree[fi, s] = cum
        q_tree[fi, n_sites - 1] = 0.0

    e_em = math.sqrt(SIN2_THETA_W) * float(g0)
    kappa_E = e_em * e_em
    beta_em = 1.0 / kappa_E

    H = np.zeros((dim, dim), dtype=complex)
    cos_Phi = np.zeros((dim, dim), dtype=complex)
    for fi in range(n_f):
        for li, m_loop in enumerate(loop_vals):
            row = li * n_f + fi
            # Unified seam electric cost (e^2 / 2) sum E_s^2 (with exact Gauss law E_s = m_loop + q_tree)
            H[row, row] += 0.5 * kappa_E * float(np.sum((m_loop + q_tree[fi]) ** 2))
    for li in range(n_loop - 1):
        for fi in range(n_f):
            r0 = li * n_f + fi
            r1 = (li + 1) * n_f + fi
            cos_Phi[r0, r1] = 0.5
            cos_Phi[r1, r0] = 0.5
    H -= beta_em * cos_Phi

    # Unweighted raw seam hopping c_{u,a}^dag U_{uv} c_{v,a} + h.c. (zero Voronoi / zero Spin(2) / zero Wilson r!)
    def apply_cdag_c(mask: int, p: int, q: int):
        if not ((mask >> q) & 1):
            return None
        m1 = mask ^ (1 << q)
        if (m1 >> p) & 1:
            return None
        sgn_q = -1.0 if ((mask & ((1 << q) - 1)).bit_count() & 1) else 1.0
        sgn_p = -1.0 if ((m1 & ((1 << p) - 1)).bit_count() & 1) else 1.0
        return (m1 | (1 << p), sgn_q * sgn_p)

    for e in range(n_sites):
        u_loc, v_loc = e, (e + 1) % n_sites
        d_loop_uv = +1 if e == n_sites - 1 else 0
        for fi, mask in enumerate(f_states):
            for a in range(2):
                p, q = 2 * u_loc + a, 2 * v_loc + a
                res = apply_cdag_c(mask, p, q)
                if res is None:
                    continue
                new_mask, fsign = res
                fj = f_index[new_mask]
                for li in range(n_loop):
                    lj = li + d_loop_uv
                    if 0 <= lj < n_loop:
                        r_dst, r_src = lj * n_f + fj, li * n_f + fi
                        H[r_dst, r_src] -= fsign
                        H[r_src, r_dst] -= fsign

    return {
        "pent_face": pent_face,
        "dim": dim,
        "n_f": n_f,
        "n_loop": n_loop,
        "f_states": f_states,
        "f_index": f_index,
        "site_occ": site_occ,
        "e_em": e_em,
        "beta_em": beta_em,
        "H": H,
        "cos_Phi": cos_Phi,
    }


# =============================================================================
# Multi-round settling & asynchronous repair-event observer journals
# =============================================================================
def settle_sphere(
    level: int,
    seed: int = 2026,
    initial_space: str = "h7",
    schedule: str = "ballot",
    max_sweeps: int = 64,
    tie_rule: str = "frozen",
    record_events: bool = False,
) -> dict:
    """Multi-round DAG settling on a complete three-contact echosahedral sphere."""
    if tie_rule not in ("frozen", "classical_redraw"):
        raise ValueError(f"unknown tie_rule {tie_rule!r}")
    board = spheres.preparation(level)
    nb = board["neighbors"].astype(np.int64)
    rows = board["primary_rows"]
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    n = len(nb)

    src = np.repeat(np.arange(n, dtype=np.int64), 3)
    dst = nb.ravel()
    keep = src < dst
    ei, ej = src[keep], dst[keep]
    n_seams = len(ei)

    rng = np.random.default_rng(seed)
    if initial_space == "h7":
        masks = np.array([H7_MASKS[int(k)] for k in rng.integers(0, 7, size=n)], dtype=np.int64)
    elif initial_space == "exterior32":
        masks = rng.integers(0, EXTERIOR_DIM, size=n, dtype=np.int64)
    else:
        raise ValueError(f"unknown initial_space {initial_space!r}")

    coin_rng = np.random.default_rng(seed + 100003)
    seam_coins = coin_rng.random((n_seams, max_sweeps + 2))
    flux = np.zeros(n_seams, dtype=np.int64)

    init_load = sum(load_of(int(m)) for m in masks)
    init_charge = sum(charge_thirds_of(int(m)) for m in masks)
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
    for cell_seams in inc:
        ordered = sorted(cell_seams, key=lambda s: edge_keys[s])
        for a_s, b_s in zip(ordered, ordered[1:]):
            if a_s not in base_deps[b_s]:
                base_deps[b_s].add(a_s)
                children[a_s].append(b_s)
    base_indeg = [len(d) for d in base_deps]
    sched_rng = np.random.default_rng(abs(hash(schedule)) % (2 ** 32))

    def execute_round(round_idx: int, allow_ties: bool):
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
                branches = seam_branches(ma, mb, int(flux[s_idx]), math.pi / 4.0)
                probs = np.array([abs(b.amplitude) ** 2 for b in branches], dtype=float)
                probs /= probs.sum()
                r_coin = float(seam_coins[s_idx, round_idx])
                choice = min(int(np.searchsorted(np.cumsum(probs), r_coin, side="right")), len(branches) - 1)
                br = branches[choice]
                dq_u = br.flux - int(flux[s_idx])
                masks[u], masks[v], flux[s_idx] = br.left, br.right, br.flux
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
        events_r = [
            (loads_before[i], strict_cnt[i], tie_cnt[i], net_dq[i], load_of(int(masks[i])))
            for i in range(n)
        ] if record_events else []
        return mu_inc_r, strict_r, tie_swaps_r, events_r

    cell_events: list[list[tuple]] = []
    if record_events:
        cell_events.append([(load_of(int(masks[i])), 0, 0, 0, load_of(int(masks[i]))) for i in range(n)])

    mu_inc_0, strict_primary, tie_total, ev_0 = execute_round(0, allow_ties=True)
    mu_increases = mu_inc_0
    if record_events:
        cell_events.append(ev_0)
    primary_masks, primary_flux = masks.copy(), flux.copy()
    primary_mu = sum(load_of(int(m)) ** 2 for m in masks)

    sweeps_used = 0
    strict_total = strict_primary
    for sw in range(1, max_sweeps + 1):
        cur_mu = sum(load_of(int(m)) ** 2 for m in masks)
        rem = sum(1 for s in range(n_seams) if abs(load_of(int(masks[ei[s]])) - load_of(int(masks[ej[s]]))) >= 2)
        if tie_rule == "frozen" and rem == 0:
            break
        if tie_rule == "classical_redraw" and cur_mu == global_mu_min:
            break
        sweeps_used = sw
        mi, st, ti, ev_s = execute_round(sw, allow_ties=(tie_rule == "classical_redraw"))
        mu_increases += mi
        strict_total += st
        tie_total += ti
        if record_events:
            cell_events.append(ev_s)

    rem_strict = sum(1 for s in range(n_seams) if abs(load_of(int(masks[ei[s]])) - load_of(int(masks[ej[s]]))) >= 2)
    final_load = sum(load_of(int(m)) for m in masks)
    final_charge = sum(charge_thirds_of(int(m)) for m in masks)
    final_mu = sum(load_of(int(m)) ** 2 for m in masks)
    return {
        "level": level,
        "n_cells": n,
        "n_seams": n_seams,
        "tie_rule": tie_rule,
        "schedule": schedule,
        "init_load": int(init_load),
        "final_load": int(final_load),
        "load_conserved": bool(init_load == final_load),
        "init_charge_thirds": int(init_charge),
        "final_charge_thirds": int(final_charge),
        "charge_conserved": bool(init_charge == final_charge),
        "init_mu": int(init_mu),
        "primary_mu": int(primary_mu),
        "final_mu": int(final_mu),
        "global_mu_min": int(global_mu_min),
        "reached_global_mu_min": bool(final_mu == global_mu_min),
        "mu_monotone_violations": int(mu_increases),
        "strict_repairs_primary": int(strict_primary),
        "strict_repairs_total": int(strict_total),
        "tie_swaps_total": int(tie_total),
        "extra_sweeps_to_quiet": int(sweeps_used),
        "remaining_strict_seams": int(rem_strict),
        "settled_quiet": bool(rem_strict == 0),
        "primary_masks": primary_masks,
        "primary_flux": primary_flux,
        "final_masks": masks.copy(),
        "final_flux": flux.copy(),
        "cell_events": cell_events,
    }


def run_event_journals(
    nb: np.ndarray,
    cell_events: list[list[tuple]],
    horizon: int | None = None,
    schedule: str = "sync",
    seed: int = 0,
    materialize_cells: list[int] | None = None,
) -> dict:
    """Asynchronous versioned repair-event observer journals (RepairEventJournal.lean)."""
    n = len(nb)
    H = (len(cell_events) - 1) if horizon is None else int(horizon)
    stride = H + 1
    total_slots = n * stride
    nb_list = [[int(nb[i, 0]), int(nb[i, 1]), int(nb[i, 2])] for i in range(n)]

    ver = [0] * n
    first_ver = [array("h", [-1]) * total_slots for _ in range(n)]
    first_slot = [array("h", [-2]) * total_slots for _ in range(n)]
    val_store: list[list[tuple | None]] = [[None] * total_slots for _ in range(n)]
    added: list[list[list[int]]] = [[] for _ in range(n)]
    for i in range(n):
        k0 = i * stride
        first_ver[i][k0] = 0
        first_slot[i][k0] = -1
        val_store[i][k0] = cell_events[0][i]
        added[i].append([k0])

    rng = np.random.default_rng(seed)

    def is_ready(c: int) -> bool:
        vc = ver[c]
        if vc >= H:
            return False
        a, b, d = nb_list[c]
        return ver[a] >= vc and ver[b] >= vc and ver[d] >= vc

    def step_owner(i: int) -> None:
        v = ver[i]
        nxt_v = v + 1
        fvi = first_ver[i]
        fsi = first_slot[i]
        vsi = val_store[i]
        own_k = i * stride + nxt_v
        fvi[own_k] = nxt_v
        fsi[own_k] = -1
        vsi[own_k] = cell_events[nxt_v][i]
        new_keys = [own_k]
        a, b, d = nb_list[i]
        for slot, j in ((0, a), (1, b), (2, d)):
            vsj = val_store[j]
            for k in added[j][v]:
                if fvi[k] == -1:
                    fvi[k] = nxt_v
                    fsi[k] = slot
                    vsi[k] = vsj[k]
                    new_keys.append(k)
        added[i].append(new_keys)
        ver[i] = nxt_v

    if schedule == "sync":
        for _ in range(H):
            for i in range(n):
                step_owner(i)
    else:
        ready_set = {i for i in range(n) if is_ready(i)}
        while ready_set:
            if schedule == "asc":
                pick = min(ready_set)
            elif schedule == "desc":
                pick = max(ready_set)
            else:
                rlist = list(ready_set)
                pick = rlist[int(rng.integers(0, len(rlist)))]
            step_owner(pick)
            for c in (pick, nb_list[pick][0], nb_list[pick][1], nb_list[pick][2]):
                if is_ready(c):
                    ready_set.add(c)
                else:
                    ready_set.discard(c)
        if any(v < H for v in ver):
            raise RuntimeError("Deadlock in repair-event journal publishing")

    digest = hashlib.sha256()
    for i in range(n):
        digest.update(first_ver[i].tobytes())
        digest.update(first_slot[i].tobytes())
        digest.update(repr([v for v in val_store[i] if v is not None]).encode())

    targets = range(n) if materialize_cells is None else materialize_cells
    known: list[dict[tuple[int, int], tuple[tuple, int, int]]] = [{} for _ in range(n)]
    for i in targets:
        fvi = first_ver[i]
        fsi = first_slot[i]
        vsi = val_store[i]
        known[i] = {
            (k // stride, k % stride): (vsi[k], int(fvi[k]), int(fsi[k]))
            for k in range(total_slots)
            if fvi[k] != -1
        }
    return {
        "n_cells": n,
        "horizon": H,
        "schedule": schedule,
        "journal_sha256": digest.hexdigest(),
        "final_journals": known,
    }
