r"""Unified carrier, CPTP seam record-writing, sphere settling, and static repair dynamics for reciprocal seam v6.

One five-mode CAR exterior carrier Lambda^*(C^3 (+) C^2) (dimension 32) paired with a local tangent
spinor and the twelve-port cell algebra underpins both stages of the law:

1. Settling pass: local fair load-evening CPTP seam writes across all three exterior contacts per cell
   monotonically reduce the integer unevenness Lyapunov functional mu = sum_x (n_x - n_bar)^2 until
   every sphere halts and settles into one confluent history and consensus causal set.
2. Settled screen field: around the quiet settled screen, fluctuations evolve under one static,
   symmetric, Hermitian repair Hamiltonian H combining curved-sphere Spin(2) Wilson-Dirac transport
   (r = 1), repulsive load-evening (mu_0 = 1.25), unified single-coupling G_SM seam flux and dual-face
   plaquettes (g_0 = 1.0, fixing e = sqrt(3/8) * g_0), and the static cell-internal oriented-mouth
   family operator H_mouth (lambda_cyc = 1.0).

The primary seven-stock register [1, 5, 1] embeds isometrically as the invariant subspace
H_7 = Lambda^0(C^5) (+) Lambda^1(C^5) (+) Lambda^2(C^2_weak) inside Lambda^*(C^5).
"""
from __future__ import annotations

import math
from collections import defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache
import hashlib
from itertools import product
from operator import index

import numpy as np

from model.candidate_laws.reciprocal_seam_v5 import spheres
from model.executable_model.carrier import CELL_SEAMS

from .geometry import build_wilson_dirac, corners_of, load_sphere

# Frozen dimensionless couplings of the unified static repair law.
WILSON_R = 1.0
LOAD_MU0 = 1.25
GAUGE_G0 = 1.0
MOUTH_LAMBDA_CYC = 1.0
# Half-round coherent fair-tie angle: one symmetric round on an isolated seam executes
# U_e(pi/8)^2 = U_e(pi/4) = (I - i SWAP)/sqrt(2), matching exact 50/50 stay/swap fairness.
SEAM_TIE_HALF_ANGLE = math.pi / 8.0

# Exact unification normalization forced by Tr(T_3^2) / Tr(Q^2) = 3/8 on C^3 (+) C^2.
SIN2_THETA_W = 3.0 / 8.0
EM_COUPLING = math.sqrt(SIN2_THETA_W) * GAUGE_G0
EM_PLAQUETTE_BETA = 1.0 / (EM_COUPLING ** 2)

# Five-mode CAR exterior algebra Lambda^*(C^3_color (+) C^2_weak):
# bits 0, 1, 2 = three color modes (Q = +1/3 each); bit 3 = weak up (Q = 0); bit 4 = weak down (Q = -1).
MODE_CHARGE_THIRDS = (1, 1, 1, 0, -3)
EXTERIOR_DIM = 32
EXTERIOR_PAIRS = tuple(product(range(EXTERIOR_DIM), repeat=2))

# Exact isometric embedding of the seven primary stocks [1, 5, 1] into Lambda^*(C^5):
#   0 -> 00000 (vacancy, load 0, Q = 0)
#   1 -> 00001 (color 0, load 1, Q = +1/3)
#   2 -> 00010 (color 1, load 1, Q = +1/3)
#   3 -> 00100 (color 2, load 1, Q = +1/3)
#   4 -> 01000 (weak up, load 1, Q = 0)
#   5 -> 10000 (weak down, load 1, Q = -1)
#   6 -> 11000 (weak up ^ weak down, load 2, Q = -1)
H7_MASKS = (0, 1, 2, 4, 8, 16, 24)
H7_SET = frozenset(H7_MASKS)
H7_INDEX = {mask: i for i, mask in enumerate(H7_MASKS)}
STOCK_PAIRS = tuple(product(range(7), repeat=2))
WEAK_UP_MASK = 8
WEAK_DOWN_MASK = 16
WEAK_DOUBLE_MASK = 24


@dataclass(frozen=True)
class ExteriorLinkTerm:
    left: int
    right: int
    flux: int
    amplitude: complex
    collar: tuple[int, int] | None
    prior_flux: int
    mode_tag: int | None = None


def exterior_load(mask: int) -> int:
    """Material load (fermion number in 0..5) of a five-mode exterior basis mask."""
    return int(mask).bit_count()


def exterior_charge_thirds(mask: int) -> int:
    """Electric charge in thirds of a five-mode exterior basis mask."""
    m = int(mask)
    return sum(MODE_CHARGE_THIRDS[k] for k in range(5) if (m >> k) & 1)


def exterior_flux_after(left: int, right: int, next_left: int, next_right: int, flux: int = 0) -> int:
    """Updated outward oriented seam flux at the left endpoint after a charge-conserving write."""
    left_change = exterior_charge_thirds(next_left) - exterior_charge_thirds(left)
    right_change = exterior_charge_thirds(next_right) - exterior_charge_thirds(right)
    if left_change + right_change != 0:
        raise ValueError("A local seam write must conserve total electric charge")
    return int(flux) + left_change


def _fermion_transfer_sign(src_mask: int, dst_mask: int, bit: int) -> float:
    """CAR sign for moving occupied mode `bit` from `src_mask` into empty slot `bit` of `dst_mask`."""
    below_src = (src_mask & ((1 << bit) - 1)).bit_count()
    below_dst = (dst_mask & ((1 << bit) - 1)).bit_count()
    return -1.0 if ((below_src + below_dst) & 1) else 1.0


@lru_cache(maxsize=65536, typed=True)
def exterior_seam_write(a: int, b: int, field: int = 0) -> tuple[ExteriorLinkTerm, ...]:
    """Unified fair load-evening CAR seam write on all 32 x 32 two-cell exterior basis pairs.

    - Equal loads (n_a == n_b): hold without transfer.
    - Odd load difference (|n_a - n_b| == 1): fair stay/swap with amplitude 1/sqrt(2) each and collar bit c.
    - Strict unevenness (|n_a - n_b| >= 2): CAR one-mode fermionic transfer from heavier to lighter cell,
      strictly reducing n_a^2 + n_b^2 by 2*(|n_a - n_b| - 1) >= 2. On the invariant primary subspace
      H_7 x H_7, the (0, 24) and (24, 0) weak-double splits produce the exact antisymmetric singlet
      (1/2)|up, down> - (1/2)|down, up> with fair collar bit c in {0, 1}.
    """
    a, b, field = map(index, (a, b, field))
    if not (0 <= a < EXTERIOR_DIM and 0 <= b < EXTERIOR_DIM):
        raise ValueError("Expected exterior masks in 0..31")
    na, nb = exterior_load(a), exterior_load(b)
    if na == nb:
        return (ExteriorLinkTerm(a, b, field, 1.0 + 0.0j, None, field, None),)
    if abs(na - nb) == 1:
        stays = {na: (a, b), nb: (b, a)}
        amp = math.sqrt(0.5)
        arms = [(c, *stays[(na + nb) // 2 + c], amp, None) for c in (0, 1)]
    elif (a, b) in ((0, WEAK_DOUBLE_MASK), (WEAK_DOUBLE_MASK, 0)):
        # Exact CAR transfer on H_7 x H_7: moving bit 3 (up) or bit 4 (down) out of c_3^dag c_4^dag |0>
        # yields the antisymmetric weak singlet (|up, down> - |down, up>) / 2 per fair collar bit c.
        arms = [
            (c, left, right, amp, None)
            for c in (0, 1)
            for left, right, amp in ((WEAK_UP_MASK, WEAK_DOWN_MASK, 0.5), (WEAK_DOWN_MASK, WEAK_UP_MASK, -0.5))
        ]
    else:
        # General strict repair outside H_7 x H_7: transfer one unoccupied mode from heavier to lighter cell.
        if na > nb:
            diff = a & ~b
            bits = [bit for bit in range(5) if (diff >> bit) & 1]
            norm = 1.0 / math.sqrt(2.0 * len(bits))
            arms = []
            for c in (0, 1):
                for bit in bits:
                    sgn = _fermion_transfer_sign(a, b, bit)
                    arms.append((c, a ^ (1 << bit), b | (1 << bit), sgn * norm, bit))
        else:
            diff = b & ~a
            bits = [bit for bit in range(5) if (diff >> bit) & 1]
            norm = 1.0 / math.sqrt(2.0 * len(bits))
            arms = []
            for c in (0, 1):
                for bit in bits:
                    sgn = _fermion_transfer_sign(b, a, bit)
                    arms.append((c, a | (1 << bit), b ^ (1 << bit), sgn * norm, bit))
    return tuple(
        ExteriorLinkTerm(
            left=left,
            right=right,
            flux=exterior_flux_after(a, b, left, right, field),
            amplitude=complex(z),
            collar=(c, na - nb),
            prior_flux=field,
            mode_tag=tag,
        )
        for c, left, right, z, tag in arms
    )


def exterior_seam_kraus(edge, contrast: float, sparse: bool = False):
    """Complete CPTP Kraus family on the full 1024-dim two-cell exterior space Lambda^*(C^5) (x) Lambda^*(C^5)."""
    if tuple(sorted(edge)) not in CELL_SEAMS or not float(contrast).is_integer():
        raise ValueError("Expected a directed native seam and integer oriented flux")
    field = int(contrast)
    if sparse:
        from scipy.sparse import coo_matrix

        entries: dict[tuple, tuple[list[int], list[int], list[complex]]] = {}
        for col, (a, b) in enumerate(EXTERIOR_PAIRS):
            na, nb = exterior_load(a), exterior_load(b)
            in_h7 = a in H7_SET and b in H7_SET
            for t in exterior_seam_write(a, b, field):
                key = (in_h7, na, nb, t.collar, t.flux, t.mode_tag)
                if key not in entries:
                    entries[key] = ([], [], [])
                rows, cols, vals = entries[key]
                rows.append(EXTERIOR_DIM * t.left + t.right)
                cols.append(col)
                vals.append(t.amplitude)
        return tuple(
            coo_matrix((vals, (rows, cols)), shape=(1024, 1024), dtype=complex).tocsr()
            for rows, cols, vals in entries.values()
        )
    channels: dict[tuple, np.ndarray] = defaultdict(lambda: np.zeros((1024, 1024), dtype=complex))
    for col, (a, b) in enumerate(EXTERIOR_PAIRS):
        na, nb = exterior_load(a), exterior_load(b)
        in_h7 = a in H7_SET and b in H7_SET
        for t in exterior_seam_write(a, b, field):
            # In H_7 x H_7, keep the exact coherent singlet Kraus grouping (na, nb, collar, flux).
            # Outside H_7 x H_7, strict transfers record the moved mode tag so distinct inputs stay orthogonal.
            key = (in_h7, na, nb, t.collar, t.flux, t.mode_tag)
            channels[key][EXTERIOR_DIM * t.left + t.right, col] += t.amplitude
    return tuple(channels.values())


@lru_cache(maxsize=64)
def _h7_kraus_at_field(field: int) -> tuple[np.ndarray, ...]:
    """Restrict the unified exterior seam write isometrically onto the invariant 49-dim subspace H_7 x H_7."""
    channels: dict[tuple, np.ndarray] = defaultdict(lambda: np.zeros((49, 49), dtype=complex))
    for col, (ia, ib) in enumerate(STOCK_PAIRS):
        ma, mb = H7_MASKS[ia], H7_MASKS[ib]
        na, nb = exterior_load(ma), exterior_load(mb)
        for t in exterior_seam_write(ma, mb, field):
            assert t.left in H7_INDEX and t.right in H7_INDEX, "H_7 x H_7 must remain invariant under seam write"
            row = 7 * H7_INDEX[t.left] + H7_INDEX[t.right]
            key = (na, nb, t.collar, t.flux)
            channels[key][row, col] += t.amplitude
    return tuple(channels.values())


def seam_kraus(edge, contrast: float) -> tuple[np.ndarray, ...]:
    """Complete CPTP Kraus family on the invariant 49-dim primary register H_7 x H_7 of Lambda^*(C^5)."""
    if tuple(sorted(edge)) not in CELL_SEAMS or not float(contrast).is_integer():
        raise ValueError("Expected a directed native seam and integer oriented flux")
    return _h7_kraus_at_field(int(contrast))


# =============================================================================
# Unified single-channel settling, multi-round DAG, repair-event journals, & QCA
# =============================================================================
def unified_two_cell_kraus(theta_half: float = SEAM_TIE_HALF_ANGLE) -> tuple[list[np.ndarray], float]:
    """One local two-cell CPTP seam-repair channel on 2-mode CAR cells (dim 4 per cell, loads 0, 1, 2).

    - Strict unevenness (|n_a - n_b| == 2): dissipative strict repair mapping |2, 0> and |0, 2> to the
      antisymmetric singlet (|up, down> - |down, up>)/sqrt(2), lowering mu = n_a^2 + n_b^2 by 2.
    - Odd ties (|n_a - n_b| == 1): coherent unitary fair exchange U_e(theta_half) = cos(theta_half) I
      - i sin(theta_half) SWAP. Over one symmetric round on an isolated seam, U_e(pi/8)^2 = U_e(pi/4)
      yields exact 1/2 stay and 1/2 swap probabilities on every sharp tie.
    - Equal loads (n_a == n_b): exact identity.

    Returns `(kraus_ops, cptp_err)` where `kraus_ops = [K_settled_unitary, K_strict_20, K_strict_02]`.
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
    cptp_err = float(np.linalg.norm(tot - np.eye(16)))
    return [K0, K_s20, K_s02], cptp_err


def tait_three_matchings(nb: np.ndarray, back: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[list[int]]]:
    """Canonical exact 3-edge-coloring (three disjoint perfect matchings) of a complete echosahedral sphere.

    Obtained via deterministic planar 4-coloring of the dual corners (5- and 6-rings) using
    min-degree degeneracy ordering and Kempe chains, then assigning each seam `c(f_1) XOR c(f_2) - 1`.
    """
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
            raise RuntimeError(f"Planar Kempe 4-coloring failed at dual corner {u}")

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
    """Disjoint matching layers induced directly by v5's sealed ballot priorities on the complete sphere."""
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


def build_seam_qca_unitary(
    n: int,
    ei: np.ndarray,
    ej: np.ndarray,
    layers: list[list[int]],
    theta_half: float = SEAM_TIE_HALF_ANGLE,
    u1_angles: np.ndarray | None = None,
) -> np.ndarray:
    """Exact settled-manifold one-particle QCA unitary U_round = U_bwd(theta_half) U_fwd(theta_half).

    Built strictly from the coherent fair-tie seam operator U_e(theta_half) = cos(theta_half) I
    - i sin(theta_half) SWAP on each disjoint matching layer, with zero hand-written Phase-2 Hamiltonian.
    """
    U = np.eye(n, dtype=complex)
    c = math.cos(theta_half)
    s = -1j * math.sin(theta_half)
    ph_all = None if u1_angles is None else np.exp(1j * u1_angles)
    for lay in list(layers) + list(reversed(layers)):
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


def run_repair_event_journals(
    nb: np.ndarray,
    cell_events: list[list[tuple]],
    horizon: int | None = None,
    schedule: str = "sync",
    seed: int = 0,
) -> dict:
    """Run asynchronous versioned repair-event journals through target version horizon H.

    Unlike v5's static initial-load-only journals, every cell `i` appends its actual round-`r`
    local repair event `cell_events[r][i]` at version `r` and merges unseen `(origin, round)`
    records from its three neighbours' version `r - 1` journals.
    """
    n = len(nb)
    max_r = len(cell_events) - 1
    H = max_r if horizon is None else int(horizon)
    if H < 0 or H > max_r:
        raise ValueError(f"horizon {H} out of range 0..{max_r}")

    ver = [0] * n
    # known[i] maps (origin, round) -> (event_tuple, admit_version, supplier_slot)
    # added[i][v] holds the exact newly admitted entries at version v; because every entry in
    # hist[j][v - 1] was already merged into hist[i][v], any unseen entry in hist[j][v] lies in added[j][v].
    known: list[dict[tuple[int, int], tuple[tuple, int, int]]] = [
        {(i, 0): (cell_events[0][i], 0, -1)} for i in range(n)
    ]
    added: list[list[list[tuple[tuple[int, int], tuple]]]] = [
        [[((i, 0), cell_events[0][i])]] for i in range(n)
    ]
    rng = np.random.default_rng(seed)

    def step_owner(i: int) -> None:
        v = ver[i]
        nxt_v = v + 1
        cur = known[i]
        new_entries: list[tuple[tuple[int, int], tuple]] = []
        own_key = (i, nxt_v)
        own_ev = cell_events[nxt_v][i]
        cur[own_key] = (own_ev, nxt_v, -1)
        new_entries.append((own_key, own_ev))
        for slot in range(3):
            j = int(nb[i, slot])
            for key, ev_val in added[j][v]:
                if key not in cur:
                    cur[key] = (ev_val, nxt_v, slot)
                    new_entries.append((key, ev_val))
        added[i].append(new_entries)
        ver[i] = nxt_v

    while any(v < H for v in ver):
        ready = [
            i
            for i in range(n)
            if ver[i] < H and all(ver[int(nb[i, s])] >= ver[i] for s in range(3))
        ]
        if not ready:
            raise RuntimeError("Deadlock in asynchronous repair-event journal publishing")
        if schedule == "sync":
            for i in ready:
                step_owner(i)
        elif schedule == "asc":
            step_owner(min(ready))
        elif schedule == "desc":
            step_owner(max(ready))
        else:
            step_owner(int(rng.choice(ready)))

    final = known
    digest = hashlib.sha256()
    for i in range(n):
        for (orig, r), (ev_val, fv, sl) in sorted(final[i].items()):
            digest.update(f"{i}:{orig}:{r}:{ev_val}:{fv}:{sl};".encode())
    return {
        "n_cells": n,
        "horizon": H,
        "schedule": schedule,
        "journal_sha256": digest.hexdigest(),
        "final_journals": final,
    }


# =============================================================================
# Phase 1: Sphere settling on complete three-contact echosahedral spheres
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
    """Settle a complete three-contact Level L sphere from a uniformly random start.

    Applies deterministic local ballot priority across a multi-round causal DAG under the chosen
    topological execution schedule (`ballot`, `asc_id`, `desc_id`, `reverse_ballot`, or random)
    until zero strict-unevenness contacts (|n_x - n_y| >= 2) remain (and, under `tie_rule="classical_redraw"`,
    until the global Lyapunov minimum is reached or `max_sweeps` completes).

    Tie rules:
    - `frozen`: odd ties (`|n_x - n_y| == 1`) draw their fair bit on pass 0 and stay decided on
      later sweeps, which repair only strict seams (`|n_x - n_y| >= 2`) until `remaining_strict_seams == 0`.
    - `classical_redraw`: odd ties redraw a fresh fair bit on every round (SSEP diffusion), allowing
      separated doubles and vacancies to meet and annihilate to the global minimum of `mu`.
    """
    if tie_rule not in ("frozen", "classical_redraw"):
        raise ValueError(f"unknown tie_rule {tie_rule!r}")
    board = spheres.preparation(level)
    nb = board["neighbors"].astype(np.int64)
    rows = board["primary_rows"]
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    n = len(nb)

    # All 3N/2 exterior seams participate (zero 1/16 seam punctures).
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

    # Deterministic per-seam coin stream keyed by seam index and round number (independent of schedule).
    coin_rng = np.random.default_rng(seed + 100003)
    seam_coins = coin_rng.random((n_seams, max_sweeps + 2))
    flux = np.zeros(n_seams, dtype=np.int64)

    init_load = sum(exterior_load(int(m)) for m in masks)
    init_charge = sum(exterior_charge_thirds(int(m)) for m in masks)
    init_mu = sum(exterior_load(int(m)) ** 2 for m in masks)
    q_min, rem_min = divmod(init_load, n)
    global_mu_min = (n - rem_min) * (q_min ** 2) + rem_min * ((q_min + 1) ** 2)

    # Acyclic per-round seam-priority DAG from local ballot keys: every incident pair is strictly ordered.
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

    def execute_dag_round(round_idx: int, allow_ties: bool) -> tuple[int, int, int, list[tuple]]:
        indeg = list(base_indeg)
        ready = [s for s in range(n_seams) if indeg[s] == 0]
        mu_inc_r = 0
        strict_r = 0
        tie_swaps_r = 0
        # Per-cell round summary: [load_before, strict_cnt, tie_swap_cnt, net_dq_thirds, load_after]
        loads_before = [exterior_load(int(m)) for m in masks]
        strict_cnt = [0] * n
        tie_cnt = [0] * n
        net_dq = [0] * n

        fired = 0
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
            fired += 1

            u, v = int(ei[s_idx]), int(ej[s_idx])
            ma, mb = int(masks[u]), int(masks[v])
            na, nb_val = exterior_load(ma), exterior_load(mb)
            gap = abs(na - nb_val)
            if gap >= 2 or (gap == 1 and allow_ties):
                terms = exterior_seam_write(ma, mb, int(flux[s_idx]))
                probs = np.array([abs(t.amplitude) ** 2 for t in terms], dtype=float)
                probs /= probs.sum()
                r_coin = float(seam_coins[s_idx, round_idx])
                cdf = np.cumsum(probs)
                choice = int(np.searchsorted(cdf, r_coin, side="right"))
                if choice >= len(terms):
                    choice = len(terms) - 1
                t = terms[choice]
                dq_u = t.flux - int(flux[s_idx])
                masks[u] = t.left
                masks[v] = t.right
                flux[s_idx] = t.flux
                new_na, new_nb = exterior_load(t.left), exterior_load(t.right)
                if (new_na ** 2 + new_nb ** 2) > (na ** 2 + nb_val ** 2):
                    mu_inc_r += 1
                if gap >= 2:
                    strict_r += 1
                    strict_cnt[u] += 1
                    strict_cnt[v] += 1
                elif t.left != ma:
                    tie_swaps_r += 1
                    tie_cnt[u] += 1
                    tie_cnt[v] += 1
                net_dq[u] += dq_u
                net_dq[v] -= dq_u

            for ch in children[s_idx]:
                indeg[ch] -= 1
                if indeg[ch] == 0:
                    ready.append(ch)
        assert fired == n_seams, "round ballot DAG had a cycle"
        events_r = [
            (loads_before[i], strict_cnt[i], tie_cnt[i], net_dq[i], exterior_load(int(masks[i])))
            for i in range(n)
        ] if record_events else []
        return mu_inc_r, strict_r, tie_swaps_r, events_r

    # Round 0 (initial preparation record before any repair) + Round 1 (primary pass)
    cell_events: list[list[tuple]] = []
    if record_events:
        cell_events.append([(exterior_load(int(masks[i])), 0, 0, 0, exterior_load(int(masks[i]))) for i in range(n)])

    mu_inc_0, strict_repairs_primary, tie_swaps_total, ev_0 = execute_dag_round(0, allow_ties=True)
    mu_increases = mu_inc_0
    if record_events:
        cell_events.append(ev_0)

    primary_masks = masks.copy()
    primary_flux = flux.copy()
    primary_mu = sum(exterior_load(int(m)) ** 2 for m in masks)

    # Continue multi-round DAG sweeps under the SAME schedule until halted!
    sweeps_used = 0
    strict_repairs_total = strict_repairs_primary
    for sw in range(1, max_sweeps + 1):
        cur_mu = sum(exterior_load(int(m)) ** 2 for m in masks)
        n_strict_left = sum(
            1 for s in range(n_seams) if abs(exterior_load(int(masks[ei[s]])) - exterior_load(int(masks[ej[s]]))) >= 2
        )
        if tie_rule == "frozen" and n_strict_left == 0:
            break
        if tie_rule == "classical_redraw" and cur_mu == global_mu_min:
            break
        sweeps_used = sw
        mu_inc_s, strict_s, tie_s, ev_s = execute_dag_round(sw, allow_ties=(tie_rule == "classical_redraw"))
        mu_increases += mu_inc_s
        strict_repairs_total += strict_s
        tie_swaps_total += tie_s
        if record_events:
            cell_events.append(ev_s)

    rem_strict = sum(
        1 for s in range(n_seams) if abs(exterior_load(int(masks[ei[s]])) - exterior_load(int(masks[ej[s]]))) >= 2
    )
    final_load = sum(exterior_load(int(m)) for m in masks)
    final_charge = sum(exterior_charge_thirds(int(m)) for m in masks)
    final_mu = sum(exterior_load(int(m)) ** 2 for m in masks)

    # Check observer 0's complete contact reach via BFS on the complete 3-contact sphere.
    visited = np.zeros(n, dtype=bool)
    visited[0] = True
    frontier = [0]
    while frontier:
        nxt = []
        for u in frontier:
            for v in nb[u]:
                vi = int(v)
                if not visited[vi]:
                    visited[vi] = True
                    nxt.append(vi)
        frontier = nxt

    return {
        "level": level,
        "n_cells": n,
        "n_seams": n_seams,
        "initial_space": initial_space,
        "schedule": schedule,
        "tie_rule": tie_rule,
        "init_load": int(init_load),
        "final_load": int(final_load),
        "load_conserved": bool(init_load == final_load),
        "init_charge_thirds": int(init_charge),
        "final_charge_thirds": int(final_charge),
        "charge_conserved": bool(init_charge == final_charge),
        "init_lyapunov_mu": int(init_mu),
        "primary_lyapunov_mu": int(primary_mu),
        "final_lyapunov_mu": int(final_mu),
        "global_mu_min": int(global_mu_min),
        "reached_global_mu_min": bool(final_mu == global_mu_min),
        "mu_monotone_violations": int(mu_increases),
        "strict_repairs_primary": int(strict_repairs_primary),
        "strict_repairs_total": int(strict_repairs_total),
        "tie_swaps_total": int(tie_swaps_total),
        "extra_sweeps_to_quiet": int(sweeps_used),
        "remaining_strict_seams": int(rem_strict),
        "settled_quiet": bool(rem_strict == 0),
        "observer0_reached_cells": int(visited.sum()),
        "primary_masks": primary_masks,
        "primary_flux": primary_flux,
        "final_masks": masks.copy(),
        "final_flux": flux.copy(),
        "cell_events": cell_events,
    }


# =============================================================================
# Phase 2: Static cell-internal oriented-mouth family operator H_mouth
# =============================================================================
@lru_cache(maxsize=1)
def _icosahedron_g4_stars() -> tuple[np.ndarray, list[np.ndarray]]:
    """Return the 3D G/4 tilt-band basis V_g4 (12x3) and twelve projected star Laplacians K_m (3x3)."""
    A = np.zeros((12, 12), dtype=float)
    for u, v in CELL_SEAMS:
        A[u, v] = 1.0
        A[v, u] = 1.0
    L = np.diag(A.sum(axis=1)) - A
    w, v = np.linalg.eigh(L)
    mask = np.abs(w - (5.0 - math.sqrt(5.0))) < 1e-6
    assert int(mask.sum()) == 3
    V_g4 = v[:, mask]
    stars = []
    for m in range(12):
        K = np.zeros((12, 12), dtype=float)
        for q in np.flatnonzero(A[m] > 0.5):
            K[m, m] += 1.0
            K[q, q] += 1.0
            K[m, q] -= 1.0
            K[q, m] -= 1.0
        stars.append(V_g4.T @ K @ V_g4)
    return V_g4, stars


def static_mouth_operator(mouths: tuple[int, int, int], lam_cyc: float = MOUTH_LAMBDA_CYC) -> np.ndarray:
    r"""Static Hermitian cell-internal family operator on the 3D G/4 tilt band.

    H_mouth = (K_0 + K_1 + K_2) + lam_cyc * (-i/2) * ([K_1, K_0] + [K_2, K_1] + [K_0, K_2]).

    Strictly invariant under cyclic gateway relabeling (0,1,2) -> (1,2,0) -> (2,0,1), odd in its
    imaginary part under orientation reversal (0,1,2) -> (0,2,1), commuting identically with the
    five-mode gauge algebra and spatial Spin(2) transport, and completely static (zero Trotter step).
    """
    _, stars = _icosahedron_g4_stars()
    k0, k1, k2 = (stars[int(m)] for m in mouths)
    h_sym = k0 + k1 + k2
    c_cyc = -0.5j * ((k1 @ k0 - k0 @ k1) + (k2 @ k1 - k1 @ k2) + (k0 @ k2 - k2 @ k0))
    return h_sym + float(lam_cyc) * c_cyc


# =============================================================================
# Phase 2: Combined interacting Level 2 pentagon + local CPTP seam record-writing
# =============================================================================
def build_combined_pentagon(
    level: int = 2,
    mu0: float = LOAD_MU0,
    g0: float = GAUGE_G0,
    wilson_r: float = WILSON_R,
    loop_cutoff: int = 2,
) -> dict:
    """Build exact combined interacting Level 2 pentagon (1260-dim at loop_cutoff=2).

    Couples Spin(2) Voronoi Wilson-Dirac fermions (r = 1.0), repulsive load-evening (+mu_0 (n_x - 1)^2),
    and compact U(1)_em electric + magnetic dual-plaquette gauge fields at the unified bare coupling
    e = sqrt(3/8) * g_0 (kappa_E = e^2, beta = 1/e^2) simultaneously in one exact Hermitian matrix.
    """
    g = load_sphere(level)
    pent_face = next(list(seq) for seq in g["corner_loops"] if len(seq) == 5)
    H_full = build_wilson_dirac(g, mass=0.0, wilson_r=wilson_r).toarray()

    n_sites = 5
    n_modes = 2 * n_sites
    edge_hops = []
    H_diag_w = np.zeros((n_modes, n_modes), dtype=complex)
    for u_loc in range(n_sites):
        u_sph = pent_face[u_loc]
        H_diag_w[2 * u_loc : 2 * u_loc + 2, 2 * u_loc : 2 * u_loc + 2] = H_full[
            2 * u_sph : 2 * u_sph + 2, 2 * u_sph : 2 * u_sph + 2
        ]
        v_loc = (u_loc + 1) % n_sites
        v_sph = pent_face[v_loc]
        edge_hops.append((u_loc, v_loc, H_full[2 * u_sph : 2 * u_sph + 2, 2 * v_sph : 2 * v_sph + 2]))

    scale = float(np.mean([np.linalg.norm(M) for _, _, M in edge_hops]))
    edge_hops = [(u, v, M / scale) for u, v, M in edge_hops]
    H_diag_w = H_diag_w / scale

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
    beta_em = 1.0 / kappa_E if kappa_E > 1e-12 else 0.0

    H = np.zeros((dim, dim), dtype=complex)
    cos_Phi = np.zeros((dim, dim), dtype=complex)

    for fi, mask in enumerate(f_states):
        w_diag = sum(float(np.real(H_diag_w[m, m])) for m in range(n_modes) if (mask >> m) & 1)
        load_pen = float(mu0) * float(np.sum((site_occ[fi] - 1) ** 2))
        for li, m_loop in enumerate(loop_vals):
            row = li * n_f + fi
            elec = 0.5 * kappa_E * float(np.sum((m_loop + q_tree[fi]) ** 2))
            H[row, row] += w_diag + load_pen + elec

    for li in range(n_loop - 1):
        for fi in range(n_f):
            r0 = li * n_f + fi
            r1 = (li + 1) * n_f + fi
            cos_Phi[r0, r1] = 0.5
            cos_Phi[r1, r0] = 0.5
    H -= beta_em * cos_Phi

    def apply_cdag_c(mask: int, p: int, q: int):
        if not ((mask >> q) & 1):
            return None
        m1 = mask ^ (1 << q)
        if (m1 >> p) & 1:
            return None
        sgn_q = -1.0 if ((mask & ((1 << q) - 1)).bit_count() & 1) else 1.0
        sgn_p = -1.0 if ((m1 & ((1 << p) - 1)).bit_count() & 1) else 1.0
        return (m1 | (1 << p), sgn_q * sgn_p)

    for e, (u_loc, v_loc, M_uv) in enumerate(edge_hops):
        d_loop_uv = +1 if e == n_sites - 1 else 0
        for fi, mask in enumerate(f_states):
            for a in range(2):
                p = 2 * u_loc + a
                for b in range(2):
                    q = 2 * v_loc + b
                    amp = M_uv[a, b]
                    if abs(amp) < 1e-14:
                        continue
                    res = apply_cdag_c(mask, p, q)
                    if res is None:
                        continue
                    new_mask, fsign = res
                    fj = f_index[new_mask]
                    for li in range(n_loop):
                        lj = li + d_loop_uv
                        if 0 <= lj < n_loop:
                            r_dst = lj * n_f + fj
                            r_src = li * n_f + fi
                            val = amp * fsign
                            H[r_dst, r_src] += val
                            H[r_src, r_dst] += np.conj(val)

    assert np.allclose(H, H.conj().T, atol=1e-12)
    return {
        "pent_face": pent_face,
        "dim": dim,
        "n_f": n_f,
        "n_loop": n_loop,
        "f_states": f_states,
        "f_index": f_index,
        "site_occ": site_occ,
        "mu0": float(mu0),
        "g0": float(g0),
        "e_em": e_em,
        "beta_em": beta_em,
        "H": H,
        "cos_Phi": cos_Phi,
    }


def build_pentagon_seam_kraus(pent: dict, u: int, v: int) -> dict[str, np.ndarray]:
    """Local CPTP seam record-writing Kraus family on tree seam (u, v) of the combined pentagon."""
    dim = pent["dim"]
    n_f = pent["n_f"]
    n_loop = pent["n_loop"]
    f_states = pent["f_states"]
    f_index = pent["f_index"]
    site_occ = pent["site_occ"]
    kraus: dict[str, np.ndarray] = {}

    def get_k(label: str) -> np.ndarray:
        if label not in kraus:
            kraus[label] = np.zeros((dim, dim), dtype=complex)
        return kraus[label]

    inv_rt2 = math.sqrt(0.5)
    for fi, mask in enumerate(f_states):
        nu, nv = int(site_occ[fi, u]), int(site_occ[fi, v])
        if abs(nu - nv) == 1:
            su = (mask >> (2 * u)) & 3
            sv = (mask >> (2 * v)) & 3
            swapped = (mask & ~(3 << (2 * u)) & ~(3 << (2 * v))) | (sv << (2 * u)) | (su << (2 * v))
            fj = f_index[swapped]
            k_stay = get_k(f"odd_{nu}{nv}_stay")
            k_swap = get_k(f"odd_{nv}{nu}_swap")
            for li in range(n_loop):
                r_in = li * n_f + fi
                r_sw = li * n_f + fj
                k_stay[r_in, r_in] += inv_rt2
                k_swap[r_sw, r_in] += inv_rt2
        else:
            k_eq = get_k(f"even_{nu}{nv}_hold")
            for li in range(n_loop):
                r_in = li * n_f + fi
                k_eq[r_in, r_in] += 1.0
    return kraus
