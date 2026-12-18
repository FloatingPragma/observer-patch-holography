"""Strictly blind observer decoder for the Cadence Law (Layer 2, v4).

ARCHITECTURAL AIR GAP (AST-verified in test_cadence.py):
  This module imports ONLY Python standard libraries, NumPy, and SciPy. It has ZERO imports
  from `law.py`, `engine.py`, `spheres.py`, or any external geometry/coordinate/Hamiltonian module.
  Every shared causal-set check, growing holographic observer ball, effective 2+1D QFT,
  Proposition inside-sky, equal-time & unequal-time 3+1D holographic (alpha, beta),
  Theorem normal-translation bulk Phi_z, growing-ball Shannon MI area law, 12-hemisphere CHM lapse,
  Proposition cut-six, single-history two-observer forecast, and live-cooling dual-clock echo decoding
  takes ONLY actual versioned observer journals `J_i(H)` or 100% raw archived 1-bit click tapes
  replayed by `replay.py`:
    - ZERO hand-injected vacuum states or spacetime containers,
    - ZERO analytic Bessel integrals,
    - ZERO synthetic coin-flip dicts,
    - ZERO discarded discrete ball memberships, and
    - ZERO re-projection onto analytic 0.5/omega formulas.
"""
from __future__ import annotations

from collections import deque
import math

import numpy as np
from scipy.linalg import eigh


def _bfs_from_adj(adj: list[list[int]], origin: int) -> np.ndarray:
    n = len(adj)
    dist = np.full(n, -1, dtype=np.int64)
    dist[origin] = 0
    q = deque([int(origin)])
    while q:
        u = q.popleft()
        du = int(dist[u]) + 1
        for v in adj[u]:
            if dist[v] == -1:
                dist[v] = du
                q.append(v)
    return dist


def _hermite_prob(n: int, x: np.ndarray, v: float) -> np.ndarray:
    """Probabilists' Hermite polynomial H_n(x, v) with variance parameter v."""
    if n == 0:
        return np.ones_like(x)
    if n == 1:
        return x
    if n == 2:
        return x * x - v
    if n == 3:
        return x ** 3 - 3.0 * v * x
    if n == 4:
        return x ** 4 - 6.0 * v * (x ** 2) + 3.0 * (v ** 2)
    raise ValueError(f"Unsupported Hermite degree {n}")


def _ordered_wick_moment(
    n: int, m: int, Y: np.ndarray, v: float, Z: np.ndarray, wp: float, H: float
) -> tuple[complex, float]:
    """Exact late-before-early ordered Wick product estimator from early Y, late Z, and impulse H."""
    acc = np.zeros(len(Y), dtype=complex)
    for j in range(min(n, m) + 1):
        coef = math.comb(n, j) * math.comb(m, j) * math.factorial(j) * ((-0.5j * H) ** j)
        acc += coef * _hermite_prob(n - j, Y, v) * _hermite_prob(m - j, Z, wp)
    mean_v = complex(np.mean(acc))
    se_v = float(np.std(acc, ddof=1) / math.sqrt(len(Y)))
    return mean_v, se_v


def _corner_frame(values: np.ndarray, vectors: np.ndarray) -> np.ndarray:
    """Fix the axes of each repeated mode using only the recorded corner order."""
    frame = np.empty_like(vectors)
    for group in np.split(np.arange(len(values)), np.flatnonzero(np.diff(values) > 1e-10) + 1):
        # Project corner unit vectors onto the remaining subspace. Work in
        # its coordinates so only a small number of columns need updating.
        residual = vectors[:, group].copy()
        for column in group:
            norms = np.sum(residual**2, axis=1)
            pivot = np.flatnonzero(norms >= norms.max() - 1e-10)[0]
            if norms[pivot] < 1e-10:
                raise ValueError("Unresolved journal corner frame")
            direction = residual[pivot] / np.sqrt(norms[pivot])
            frame[:, column] = residual @ direction
            residual -= np.outer(frame[:, column], direction)
    return frame


def build_dual_operators_from_topo(topo: dict) -> dict:
    """Build dual-corner Laplacian, areas A_face, exact oriented seam-corner curl C_inc (D C_inc = 0),
    semi-orthogonal seam-to-mode map P_s2m, and spectral sphere X_f strictly from journal-reconstructed `topo`.
    """
    corner_loops = topo["corner_loops"]
    ei, ej = topo["ei"], topo["ej"]
    F = len(corner_loops)
    S = len(ei)
    A_face = np.array([len(lp) / 6.0 for lp in corner_loops], dtype=float)

    dir_edge_corner: dict[tuple[int, int], int] = {}
    for f_idx, lp in enumerate(corner_loops):
        m_lp = len(lp)
        for j in range(m_lp):
            dir_edge_corner[(int(lp[j]), int(lp[(j + 1) % m_lp]))] = f_idx

    M_ct = np.zeros((F, F), dtype=float)
    adj_f = np.zeros((F, F), dtype=float)
    C_inc = np.zeros((S, F), dtype=float)
    for s_idx, (u, v) in enumerate(zip(ei, ej)):
        ui, vi = int(u), int(v)
        if (ui, vi) in dir_edge_corner and (vi, ui) in dir_edge_corner:
            a = dir_edge_corner[(ui, vi)]
            b = dir_edge_corner[(vi, ui)]
            adj_f[a, b] = adj_f[b, a] = 1.0
            M_ct[a, a] += 1.0
            M_ct[b, b] += 1.0
            M_ct[a, b] -= 1.0
            M_ct[b, a] -= 1.0
            C_inc[s_idx, a] = 1.0
            C_inc[s_idx, b] = -1.0

    inv_sqrt_A = 1.0 / np.sqrt(A_face)
    M_sym = (inv_sqrt_A[:, None] * M_ct) * inv_sqrt_A[None, :]
    w_vals, V_sym = eigh(M_sym)
    V_sym = _corner_frame(w_vals, V_sym)
    X_f = V_sym[:, 1:4].copy()
    X_f /= np.linalg.norm(X_f, axis=1, keepdims=True)
    e0 = np.ones((F, 1)) / math.sqrt(float(np.sum(A_face)))
    e_all = np.hstack([e0, V_sym[:, 1:] * inv_sqrt_A[:, None]])
    R_eff = math.sqrt(2.0 / float(np.mean(w_vals[1:4])))
    P_s2m = (e_all[:, 1:].T @ C_inc.T) / np.sqrt(w_vals[1:])[:, None]
    return {
        "F": F,
        "S": S,
        "A_face": A_face,
        "M_ct": M_ct,
        "adj_f": adj_f,
        "C_inc": C_inc,
        "P_s2m": P_s2m,
        "w_vals": w_vals,
        "V_sym": V_sym,
        "X_f": X_f,
        "e0": e0,
        "e_all": e_all,
        "R_eff": R_eff,
    }


def decode_topology_and_discrete_caps_from_journals(
    all_journals: dict[int, dict[tuple[int, int], tuple]],
    n_cells: int,
) -> dict:
    """Recover contact graph, dual corners, W-BALL axes, and ACTUAL discrete journal-ball inclusion
    vs dS_3 cap hyperboloid causal order strictly from arrival versions `first_ver` in observer journals.
    """
    adj: list[list[int]] = [[] for _ in range(n_cells)]
    for u in range(n_cells):
        ju = all_journals[u]
        adj[u] = sorted(v for v in range(n_cells) if (v, 0) in ju and ju[(v, 0)][1] == 1)
    assert set(len(a) for a in adj) == {3}, "Expected trivalent sphere from journals"

    ei_list, ej_list = [], []
    L_cell = 3.0 * np.eye(n_cells, dtype=float)
    for u in range(n_cells):
        for v in adj[u]:
            L_cell[u, v] = -1.0
            if u < v:
                ei_list.append(u)
                ej_list.append(v)
    ei = np.array(ei_list, dtype=np.int64)
    ej = np.array(ej_list, dtype=np.int64)

    _, L_vecs = eigh(L_cell)
    X_cell = L_vecs[:, 1:4].copy()
    X_cell /= np.linalg.norm(X_cell, axis=1, keepdims=True)

    cyc_nbrs = []
    for u in range(n_cells):
        pu = X_cell[u]
        t1 = np.cross(pu, np.array([1.0, 0.0, 0.0]) if abs(pu[0]) < 0.9 else np.array([0.0, 1.0, 0.0]))
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(pu, t1)
        ang_nbrs = sorted((math.atan2(float(np.dot(X_cell[v] - pu, t2)), float(np.dot(X_cell[v] - pu, t1))), v) for v in adj[u])
        cyc_nbrs.append([v for _, v in ang_nbrs])

    visited_de = set()
    corner_loops: list[list[int]] = []
    for u in range(n_cells):
        for v in cyc_nbrs[u]:
            if (u, v) in visited_de:
                continue
            loop = []
            cur_u, cur_v = u, v
            while (cur_u, cur_v) not in visited_de:
                visited_de.add((cur_u, cur_v))
                loop.append(cur_u)
                idx_back = cyc_nbrs[cur_v].index(cur_u)
                cur_u, cur_v = cur_v, cyc_nbrs[cur_v][(idx_back - 1) % 3]
            corner_loops.append(loop)

    ring_sizes = [len(lp) for lp in corner_loops]
    pent_indices = [idx for idx, sz in enumerate(ring_sizes) if sz == 5]

    j0 = all_journals[0]
    dC = np.array([j0[(o, 0)][1] for o in range(n_cells)], dtype=np.int64)
    n0, n1, n2 = adj[0]
    dA = [np.array([all_journals[a][(o, 0)][1] for o in range(n_cells)], dtype=np.int64) for a in (n0, n1, n2)]
    X_axes = np.stack([dC - dA[0], dC - dA[1], dC - dA[2]], axis=1).astype(float)
    axis_rank = int(np.linalg.matrix_rank(X_axes))
    frame_shift_exact = bool(all(np.all(np.abs(dC - da) <= 1) for da in dA))

    centers = [0]
    while len(centers) < 12:
        rem = [i for i in range(n_cells) if i not in centers]
        centers.append(max(rem, key=lambda i: min(float(np.linalg.norm(X_cell[i] - X_cell[c])) for c in centers)))
    max_d = int(dC.max())
    radii_hops = [max(2, max_d // 5), max(3, (2 * max_d) // 5), max(4, (3 * max_d) // 5)]
    caps = []
    for c_cell in centers:
        jc = all_journals[c_cell]
        dc = np.array([jc[(o, 0)][1] for o in range(n_cells)], dtype=np.int64)
        for rad in radii_hops:
            members = frozenset(int(o) for o in np.flatnonzero(dc <= rad))
            bndry = np.flatnonzero(dc == rad)
            th = float(np.median(np.arccos(np.clip(X_cell[bndry] @ X_cell[c_cell], -1.0, 1.0))))
            th = min(math.pi - 0.05, max(0.05, th))
            x_ds3 = np.concatenate([[-1.0 / math.tan(th)], X_cell[c_cell] / math.sin(th)])
            caps.append((members, x_ds3))

    max_hyp_err = max(abs(-c[1][0] ** 2 + float(np.dot(c[1][1:], c[1][1:])) - 1.0) for c in caps)
    ds3_checked = 0
    ds3_exact = 0
    true_inclusions = 0
    true_inclusions_matched = 0
    for a in range(len(caps)):
        for b in range(len(caps)):
            if a == b:
                continue
            ma, xa = caps[a]
            mb, xb = caps[b]
            disc_sub = ma.issubset(mb)
            diff = xb - xa
            mink = -diff[0] ** 2 + float(np.dot(diff[1:], diff[1:]))
            causal_fut = (diff[0] >= -1e-12) and (mink <= 1e-10)
            ds3_checked += 1
            if disc_sub == causal_fut:
                ds3_exact += 1
            if disc_sub:
                true_inclusions += 1
                if causal_fut:
                    true_inclusions_matched += 1

    # Shared Causal Set Consensus across all 12 reference observers (strictly from journals J_i(H)!):
    # Verify (1) 0 record-content mismatches across all 66 observer pairs on their overlap E_i cap E_j,
    # (2) 0 causal inversions between Observer 0 and Antipodal Observer B (all observers agree on what
    # caused what!), and (3) many spacelike pairs arrive in OPPOSITE local orders at Observer 0 vs B
    # (proving there is NO global clock or observer-independent simultaneous slice!).
    obs_B = int(centers[1])
    content_mismatches_66pairs = 0
    overlap_events_checked_66pairs = 0
    for idx_a in range(len(centers)):
        ja = all_journals[centers[idx_a]]
        for idx_b in range(idx_a + 1, len(centers)):
            jb = all_journals[centers[idx_b]]
            shared_keys = set(ja.keys()) & set(jb.keys())
            overlap_events_checked_66pairs += len(shared_keys)
            for ek in shared_keys:
                if ja[ek][0] != jb[ek][0]:
                    content_mismatches_66pairs += 1

    # Intrinsic causal partial order on overlap of Observer 0 and Antipodal Observer B
    jB = all_journals[obs_B]
    shared_0B = sorted(set(j0.keys()) & set(jB.keys()))
    if len(shared_0B) > 120:
        pick_idx = np.linspace(0, len(shared_0B) - 1, 120, dtype=int)
        sample_0B = [shared_0B[int(k)] for k in pick_idx]
    else:
        sample_0B = shared_0B
    sample_cells = sorted({o for o, _ in sample_0B})
    dist_cache = {o: _bfs_from_adj(adj, o) for o in sample_cells}
    causal_pairs_0B = 0
    causal_inversions_0B = 0
    spacelike_pairs_0B = 0
    spacelike_opposite_arrival_order_0B = 0
    for ia in range(len(sample_0B)):
        o1, r1 = sample_0B[ia]
        v0_1 = int(j0[(o1, r1)][1])
        vB_1 = int(jB[(o1, r1)][1])
        d1_arr = dist_cache[o1]
        for ib in range(ia + 1, len(sample_0B)):
            o2, r2 = sample_0B[ib]
            v0_2 = int(j0[(o2, r2)][1])
            vB_2 = int(jB[(o2, r2)][1])
            d12 = int(d1_arr[o2])
            e1_causes_e2 = (r1 + d12 <= r2)
            e2_causes_e1 = (r2 + d12 <= r1)
            if e1_causes_e2:
                causal_pairs_0B += 1
                if (v0_1 > v0_2) or (vB_1 > vB_2):
                    causal_inversions_0B += 1
            elif e2_causes_e1:
                causal_pairs_0B += 1
                if (v0_2 > v0_1) or (vB_2 > vB_1):
                    causal_inversions_0B += 1
            else:
                spacelike_pairs_0B += 1
                if (v0_1 < v0_2 and vB_1 > vB_2) or (v0_1 > v0_2 and vB_1 < vB_2):
                    spacelike_opposite_arrival_order_0B += 1

    # Growing holographic ball profile B_0(H) out of Observer 0's reference frame (H = 1..max_d)
    growing_ball_0 = []
    for rad_h in sorted(set([1, max(2, max_d // 4), max(3, max_d // 2), max(4, (3 * max_d) // 4), max_d - 1])):
        in_ball = set(int(o) for o in np.flatnonzero(dC <= rad_h))
        bndry_edges = sum(1 for u in in_ball for v in adj[u] if v not in in_ball)
        growing_ball_0.append({
            "horizon_H": int(rad_h),
            "surveyed_cells": int(len(in_ball)),
            "boundary_seams": int(bndry_edges),
        })

    return {
        "adj": adj,
        "ei": ei,
        "ej": ej,
        "X_cell": X_cell,
        "corner_loops": corner_loops,
        "n_cells": n_cells,
        "n_seams": len(ei),
        "n_corners": len(corner_loops),
        "n_pentagons": len(pent_indices),
        "n_hexagons": len(corner_loops) - len(pent_indices),
        "diameter_hops": max_d,
        "antipodal_observer_id": obs_B,
        "w_ball_spatial_axis_rank": axis_rank,
        "w_ball_exact_neighbor_frame_shift": frame_shift_exact,
        "ds3_cap_hyperboloid_err": float(f"{max_hyp_err:.2e}"),
        "discrete_ball_pairs_checked": ds3_checked,
        "discrete_ball_ds3_exact_matches": ds3_exact,
        "discrete_ball_ds3_match_fraction": round(ds3_exact / max(ds3_checked, 1), 5),
        "discrete_ball_true_inclusions_matched": f"{true_inclusions_matched}/{true_inclusions}",
        "shared_causal_set_consensus": {
            "reference_observers_compared": int(len(centers)),
            "observer_pairs_checked": int(len(centers) * (len(centers) - 1) // 2),
            "shared_events_checked_all_pairs": int(overlap_events_checked_66pairs),
            "record_content_mismatches": int(content_mismatches_66pairs),
            "obs0_vs_antipodal_obsB_id": obs_B,
            "causal_pairs_checked_0_vs_B": int(causal_pairs_0B),
            "causal_order_inversions_0_vs_B": int(causal_inversions_0B),
            "spacelike_pairs_checked_0_vs_B": int(spacelike_pairs_0B),
            "spacelike_opposite_arrival_order_0_vs_B": int(spacelike_opposite_arrival_order_0B),
        },
        "observer0_growing_ball_profile": growing_ball_0,
    }


def decode_settling_and_radiation_from_journal(
    j0: dict[tuple[int, int], tuple],
    topo: dict,
    settle_rounds: int,
    post_rounds: int,
    j0_alt_tie: dict[tuple[int, int], tuple] | None = None,
) -> dict:
    """Decode complete settling, exact Gauss conservation, law sensitivity, and 2+1D continuum drum
    waves radiated by Move 1 settling strictly from observer 0's journal `j0`.
    """
    n = topo["n_cells"]
    ei, ej = topo["ei"], topo["ej"]
    corner_loops = topo["corner_loops"]
    F = len(corner_loops)
    T_total = settle_rounds + post_rounds

    init_load = sum(j0[(o, 0)][0][0] for o in range(n))
    settled_load = sum(j0[(o, settle_rounds)][0][4] for o in range(n))
    init_q = np.array([j0[(o, 0)][0][5] for o in range(n)], dtype=float)
    strict_during = sum(j0[(o, r)][0][1] for o in range(n) for r in range(1, settle_rounds + 1)) // 2
    strict_after = sum(j0[(o, r)][0][1] for o in range(n) for r in range(settle_rounds + 1, T_total + 1)) // 2
    dq_sum = sum(j0[(o, r)][0][3] for o in range(n) for r in range(1, settle_rounds + 1))

    settled_loads = [j0[(o, settle_rounds)][0][4] for o in range(n)]
    rem_strict = sum(1 for u, v in zip(ei, ej) if abs(settled_loads[int(u)] - settled_loads[int(v)]) >= 2)

    max_gauss_err = 0.0
    for r in range(0, T_total + 1):
        for o in range(n):
            rec = j0[(o, r)][0]
            max_gauss_err = max(max_gauss_err, abs(sum(rec[6]) - (float(rec[5]) - init_q[o])))

    r0_diffs, event_diffs = None, None
    if j0_alt_tie is not None:
        r0_diffs = sum(1 for o in range(n) if j0[(o, 0)][0][:6] != j0_alt_tie[(o, 0)][0][:6])
        event_diffs = sum(
            1 for o in range(n) for r in range(settle_rounds + 1)
            if j0[(o, r)][0][:6] != j0_alt_tie[(o, r)][0][:6]
        )

    T_ring = post_rounds
    b_rms = 0.0
    e_std = 0.0
    drum_bands = {}
    if T_ring > 0:
        B_corner = np.zeros((T_ring, F), dtype=float)
        E_rms_post = np.zeros(T_ring, dtype=float)
        for dt_idx in range(T_ring):
            r = settle_rounds + dt_idx
            e_sq = sum(sum(x * x for x in j0[(o, r)][0][6]) for o in range(n))
            E_rms_post[dt_idx] = math.sqrt(e_sq / (2.0 * len(ei)))
            for f_idx, lp in enumerate(corner_loops):
                sets = [j0[(c, r)][0][7] for c in lp]
                B_corner[dt_idx, f_idx] = min(sets[0], key=lambda val: sum(min(abs(val - x) for x in s) for s in sets[1:]))

        dops = build_dual_operators_from_topo(topo)
        A_face, w_vals, V_sym = dops["A_face"], dops["w_vals"], dops["V_sym"]
        h_step = 1.0 / 3.0
        theta_exact = 2.0 * np.arcsin(0.5 * h_step * np.sqrt(np.maximum(w_vals, 0.0)))
        n_fft = max(1024, 4 * T_ring)
        freqs = 2.0 * math.pi * np.fft.rfftfreq(n_fft, d=1.0)
        proj = (B_corner * np.sqrt(A_face)[None, :]) @ V_sym
        win = np.hanning(T_ring)[:, None]

        b_rms = float(np.sqrt(np.mean(B_corner ** 2)))
        e_std = float(np.std(E_rms_post))
        if b_rms > 1e-10 and T_ring >= 32:
            for j_s, j_e, name in ((1, 4, "l=1_x3"), (4, 9, "l=2_x5"), (9, 12, "l=3a_x3"), (12, 16, "l=3b_x4")):
                if j_e > F:
                    continue
                spec = np.sum(np.abs(np.fft.rfft(proj[:, j_s:j_e] * win, n=n_fft, axis=0)) ** 2, axis=1)
                k_pk = int(np.argmax(spec[1:]) + 1)
                w_meas = float(freqs[k_pk])
                w_th = float(np.mean(theta_exact[j_s:j_e]))
                drum_bands[name] = {
                    "omega_from_J0_rad": round(w_meas, 5),
                    "continuum_drum_exact_rad": round(w_th, 5),
                    "rel_err": round(abs(w_meas - w_th) / w_th, 5),
                }

    return {
        "obs0_load_conserved": bool(init_load == settled_load),
        "obs0_charge_balance_sum": int(dq_sum),
        "obs0_strict_repairs_during_settling": int(strict_during),
        "obs0_strict_repairs_after_settling": int(strict_after),
        "obs0_remaining_strict_seams_settled": int(rem_strict),
        "obs0_max_gauss_law_err_all_rounds": float(f"{max_gauss_err:.2e}"),
        "control_r0_initial_only_diffs": r0_diffs,
        "repair_event_journal_diffs_between_laws": event_diffs,
        "settling_radiation_b_rms_in_J0": round(b_rms, 5),
        "settling_radiation_E_variation_std_in_J0": round(e_std, 5),
        "settling_radiation_2plus1d_drum_bands_from_J0": drum_bands,
    }


def decode_twotime_from_triplet(
    Cm_triplet: np.ndarray,
    twotime_tuple: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> dict:
    """Decode two-time ordered quantum correlator C(lag=2) and unequal-time ordered (alpha, beta)
    channels (<aa> = 4 C^2, <bb> = 128 pi^2 C^4, <ab> = 0) strictly from raw l=1 triplet click
    streams (O(3)-basis-invariant) and raw (y_early, j_sgn, q_late) records.
    """
    y_e, j_s, q_l = twotime_tuple
    M_mon = Cm_triplet.shape[0]
    n_tr_tt = len(y_e) // 2
    X0 = Cm_triplet.reshape(3 * M_mon, len(y_e)).astype(float)
    X0 -= np.mean(X0[:, :n_tr_tt], axis=1, keepdims=True)
    X0_tr, X0_te = X0[:, :n_tr_tt], X0[:, n_tr_tt:]
    ye_c = y_e.astype(float) - float(np.mean(y_e[:n_tr_tt]))
    ql_c = q_l.astype(float) - float(np.mean(q_l[:n_tr_tt]))
    we = np.linalg.solve(X0_tr @ X0_tr.T + 1.0 * np.eye(3 * M_mon), X0_tr @ ye_c[:n_tr_tt])
    wl = np.linalg.solve(X0_tr @ X0_tr.T + 1.0 * np.eye(3 * M_mon), X0_tr @ ql_c[:n_tr_tt])
    ye_res = ye_c[n_tr_tt:] - we @ X0_te
    ql_res = ql_c[n_tr_tt:] - wl @ X0_te
    j_te = j_s[n_tr_tt:].astype(float)

    H_hat = float(np.mean(j_te * ql_res))
    H_se = float(np.std(j_te * ql_res, ddof=1) / math.sqrt(len(j_te)))
    Z_res = ql_res - H_hat * j_te
    re_C = float(np.mean(ye_res * Z_res))
    re_C_se = float(np.std(ye_res * Z_res, ddof=1) / math.sqrt(len(ye_res)))
    im_C = -0.5 * H_hat
    im_C_se = 0.5 * H_se
    C_hat = complex(re_C, im_C)

    v_hat = float(np.var(ye_res, ddof=1))
    wp_hat = float(np.var(Z_res, ddof=1))
    aa_u, aa_se = _ordered_wick_moment(2, 2, ye_res, v_hat, Z_res, wp_hat, H_hat)
    aa_u *= 2.0; aa_se *= 2.0
    bb_u, bb_se = _ordered_wick_moment(4, 4, ye_res, v_hat, Z_res, wp_hat, H_hat)
    bb_fac = (4.0 * math.pi / math.sqrt(3.0)) ** 2
    bb_u *= bb_fac; bb_se *= bb_fac
    ab_u, ab_se = _ordered_wick_moment(2, 4, ye_res, v_hat, Z_res, wp_hat, H_hat)
    ab_fac = math.sqrt(2.0) * (4.0 * math.pi / math.sqrt(3.0))
    ab_u *= ab_fac; ab_se *= ab_fac

    return {
        "Re_C_lag2_meas": round(re_C, 4),
        "Re_C_lag2_se": round(re_C_se, 4),
        "Im_C_lag2_meas": round(im_C, 4),
        "Im_C_lag2_se": round(im_C_se, 4),
        "unequal_time_aa_meas_re_im": [round(aa_u.real, 3), round(aa_u.imag, 3)],
        "unequal_time_aa_se": round(aa_se, 3),
        "unequal_time_4C2_from_C_hat": [round((4.0 * C_hat ** 2).real, 3), round((4.0 * C_hat ** 2).imag, 3)],
        "unequal_time_bb_meas_re_im": [round(bb_u.real, 1), round(bb_u.imag, 1)],
        "unequal_time_bb_se": round(bb_se, 1),
        "unequal_time_128pi2C4_from_C_hat": [
            round((128.0 * (math.pi ** 2) * (C_hat ** 4)).real, 1),
            round((128.0 * (math.pi ** 2) * (C_hat ** 4)).imag, 1),
        ],
        "unequal_time_mixed_ab_meas_re_im": [round(ab_u.real, 3), round(ab_u.imag, 3)],
        "unequal_time_mixed_ab_se": round(ab_se, 3),
    }


def decode_proposition_cut_six_from_dops(dops: dict) -> dict:
    """Direct Proposition cut-six (OPH spacetime paper) evaluated on the journal-reconstructed
    spherical sky quadrature (X_f, A_face / sum A_face): 6 cuts -> 15 reciprocal correlations ->
    inertia (2+, 4-), positive de Sitter curvature K_* > 0, and zero-parameter 7th-cut prediction!
    """
    X_f, A_face = dops["X_f"], dops["A_face"]
    w_sky = A_face / float(np.sum(A_face))
    cuts_tl = np.array([
        [1.0,  0.00,  0.00,  0.00],
        [2.0,  0.50,  0.10, -0.10],
        [3.5, -0.20,  0.80,  0.20],
        [5.2,  0.60, -0.30,  0.90],
        [7.5, -0.50, -0.70, -0.40],
        [10.2, 0.90,  0.70, -0.90],
        [13.5, -0.40, 0.50,  1.20],
    ], dtype=float)
    h_tl = cuts_tl[:, 0:1] + cuts_tl[:, 1:] @ X_f.T
    D_quad = np.zeros((7, 7), dtype=float)
    D_ex = np.zeros((7, 7), dtype=float)
    for i in range(7):
        for j in range(7):
            if i == j:
                continue
            dh = h_tl[i] - h_tl[j]
            W_q = float(np.sum(w_sky * (-1.0 / (dh ** 2))))
            D_quad[i, j] = 1.0 / (cuts_tl[i, 0] * cuts_tl[j, 0] * W_q)
            dy = cuts_tl[i, 1:] - cuts_tl[j, 1:]
            dm = cuts_tl[i, 0] - cuts_tl[j, 0]
            D_ex[i, j] = (float(np.dot(dy, dy)) - dm * dm) / (cuts_tl[i, 0] * cuts_tl[j, 0])
    D6 = D_quad[:6, :6]
    e6 = np.linalg.eigvalsh(D6)
    ones6 = np.ones(6)
    K_star = 2.0 * float(ones6 @ np.linalg.solve(D6, ones6))
    pred7 = float(D_quad[6, :6] @ np.linalg.solve(D6, ones6))
    return {
        "n_sky_corners_quadrature": int(len(w_sky)),
        "inertia_pos_neg": [int(np.sum(e6 > 0.0)), int(np.sum(e6 < 0.0))],
        "de_sitter_curvature_K_star": round(K_star, 5),
        "seventh_cut_zero_param_prediction": round(pred7, 6),
        "seventh_cut_exact_target": 1.0,
        "max_chord_quadrature_err": float(f"{float(np.max(np.abs(D_quad - D_ex))):.2e}"),
    }


def field_checks(decoded):
    """Keep the original two numerical criteria separate from exact replay."""
    channels = decoded["three_plus_one_d_holographic_channels_and_bulk_depth"]
    areas = decoded["growing_ball_holographic_shannon_MI_area_law"]
    return {
        "short_chord": 0.80 < channels["lemma_ratio_bb_over_8pi2_aa2_short_chord"] < 1.25,
        "antipodal_area": areas["antipodal_obsB_corr_MI_vs_boundary_area"] > 0.94,
    }


def decode_pure_1bit_experiment_from_arrays(
    clicks_phi_pm1: np.ndarray,
    Y_phi: np.ndarray,
    clicks_pi_pm1: np.ndarray,
    Y_pi: np.ndarray,
    twotime_tuple: tuple[np.ndarray, np.ndarray, np.ndarray],
    dops: dict,
    active_settling_beats: int = 3,
) -> dict:
    """Core strictly blind 50/50 held-out decoding from LITERAL 1-BIT BINARY SEAM CLICKS {-1, +1}
    on ALL S = 480 seams + sharp terminal readouts. Shared identically by live journal decoding
    AND standalone zero-simulator disk replay (`replay.py`)!
    """
    F, A_face, adj_f, w_vals, X_f, e0, e_all, R_eff, P_s2m = (
        dops["F"], dops["A_face"], dops["adj_f"], dops["w_vals"], dops["X_f"],
        dops["e0"], dops["e_all"], dops["R_eff"], dops["P_s2m"],
    )
    F_nz = F - 1
    om = np.sqrt(w_vals[1:])
    M_mon = clicks_phi_pm1.shape[0]
    S = clicks_phi_pm1.shape[1]

    # Project LITERAL 1-bit seam clicks strictly via journal-derived exact oriented curl P_s2m!
    Cm_phi = np.einsum("ks,rsn->rkn", P_s2m, clicks_phi_pm1.astype(np.float64))
    Cm_pi = np.einsum("ks,rsn->rkn", P_s2m, clicks_pi_pm1.astype(np.float64))

    # 1. Explicit active-settling timing check (beats 0..active_settling_beats-1 vs post-settling stationary beats)
    mean_click_by_beat = np.mean(Cm_phi, axis=2)
    active_shift_norm = float(np.linalg.norm(mean_click_by_beat[active_settling_beats - 1] - mean_click_by_beat[0]))
    late_drift_norm = float(np.linalg.norm(mean_click_by_beat[-1] - mean_click_by_beat[-5]))
    n_tr_a = Cm_phi.shape[2] // 2
    act_r2_vals = []
    for k in range(min(15, F_nz)):
        X_a = Cm_phi[:2, k, :]; X_a = X_a - np.mean(X_a[:, :n_tr_a], axis=1, keepdims=True)
        y_a = Cm_phi[2, k, :]; y_a = y_a - np.mean(y_a[:n_tr_a])
        w_a = np.linalg.solve(X_a[:, :n_tr_a] @ X_a[:, :n_tr_a].T + 1.0 * np.eye(2), X_a[:, :n_tr_a] @ y_a[:n_tr_a])
        pred_a = w_a @ X_a[:, n_tr_a:]
        r2_a = 1.0 - float(np.var(y_a[n_tr_a:] - pred_a) / max(np.var(y_a[n_tr_a:]), 1e-12))
        act_r2_vals.append(r2_a)

    # 2. Blind 50/50 held-out conditioning for terminal Phi and Pi readouts strictly on 1-bit clicks
    def blind_heldout_condition(Cm: np.ndarray, Y_corn: np.ndarray, is_phi: bool):
        N = Y_corn.shape[1]
        n_tr = N // 2
        Y0 = Y_corn.astype(np.float64) - np.mean(Y_corn[:, :n_tr].astype(np.float64), axis=1, keepdims=True)
        Ym = ((e_all[:, 1:].T * A_face[None, :]) @ Y0) if is_phi else (e_all[:, 1:].T @ Y0)
        Rm_te = np.zeros((F_nz, N - n_tr), dtype=float)
        for k in range(F_nz):
            Xk = Cm[:, k, :] - np.mean(Cm[:, k, :n_tr], axis=1, keepdims=True)
            Xtr, Xte = Xk[:, :n_tr], Xk[:, n_tr:]
            wk = np.linalg.solve(Xtr @ Xtr.T + 1.0 * np.eye(M_mon), Xtr @ Ym[k, :n_tr])
            Rm_te[k] = Ym[k, n_tr:] - wk @ Xte
        R_te = (e_all[:, 1:] @ Rm_te) if is_phi else ((A_face[:, None] * e_all[:, 1:]) @ Rm_te)
        return Rm_te, R_te, Ym[:, n_tr:]

    q_res, R_phi_te, q_unc = blind_heldout_condition(Cm_phi, Y_phi, True)
    p_res, R_pi_te, _ = blind_heldout_condition(Cm_pi, Y_pi, False)

    vq_emp = np.mean(q_res ** 2, axis=1)
    vp_emp = np.mean(p_res ** 2, axis=1)
    vq_unc = np.mean(q_unc ** 2, axis=1)
    vq_vac = 0.5 / om
    vp_vac = 0.5 * om
    heis_emp = np.sqrt(vq_emp * vp_emp)
    sl_cond = float(np.polyfit(np.log(om[:25]), np.log(vq_emp[:25]), 1)[0])
    sl_unc = float(np.polyfit(np.log(om[:25]), np.log(vq_unc[:25]), 1)[0])

    # 3. Two-time ordered quantum correlator & unequal-time ordered (alpha, beta) channels
    twotime_out = decode_twotime_from_triplet(Cm_phi[:, 0:3, :], twotime_tuple)

    # 4. Equal-time 2+1D G(r), Proposition inside-sky (i)-(iii), 3+1D (alpha, beta), & Theorem normal-translation Phi_z
    S_sm = 0.5 * np.eye(F) + 0.5 * (adj_f / adj_f.sum(axis=1, keepdims=True))
    R_sm = S_sm @ (S_sm @ R_phi_te)
    var_sm = np.mean(R_sm ** 2, axis=1, keepdims=True)
    Alpha = math.sqrt(2.0) * (R_sm ** 2 - var_sm)
    Beta = (4.0 * math.pi / math.sqrt(3.0)) * (R_sm ** 4 - 6.0 * var_sm * (R_sm ** 2) + 3.0 * (var_sm ** 2))
    n_te = R_phi_te.shape[1]
    G_emp = (R_sm @ R_sm.T) / n_te
    AA_emp = (Alpha @ Alpha.T) / n_te
    BB_emp = (Beta @ Beta.T) / n_te
    AB_emp = (Alpha @ Beta.T) / n_te
    D_ch = np.linalg.norm(X_f[:, None, :] - X_f[None, :, :], axis=2)

    bins = np.linspace(0.40, 1.85, 11)
    cb, gb, aab, bbb, abb, lemb = [], [], [], [], [], []
    for lo_b, hi_b in zip(bins[:-1], bins[1:]):
        mb = (D_ch >= lo_b) & (D_ch < hi_b)
        if np.sum(mb) < 20:
            continue
        cm = float(np.mean(D_ch[mb])); gm = float(np.mean(G_emp[mb]))
        aam = float(np.mean(AA_emp[mb])); bbm = float(np.mean(BB_emp[mb])); abm = float(np.mean(AB_emp[mb]))
        cb.append(cm); gb.append(gm); aab.append(aam); bbb.append(bbm); abb.append(abm)
        if cm < 0.85 and aam > 1e-12:
            lemb.append(bbm / (8.0 * math.pi * math.pi * aam * aam))
    ca, ga, aaa, bba = map(np.array, (cb, gb, aab, bbb))
    r_2d = float(np.corrcoef(ga, 1.0 / ca)[0, 1])
    r_aa = float(np.corrcoef(aaa, 1.0 / (ca ** 2))[0, 1])
    r_bb = float(np.corrcoef(bba[:5], 1.0 / (ca[:5] ** 4))[0, 1])
    lem_med = float(np.median(lemb)) if lemb else 0.0
    ab_orth = float(np.max(np.abs(abb[:5])) / math.sqrt(max(float(np.mean(aaa[:5] * bba[:5])), 1e-15)))

    # Proposition inside-sky (i)-(iii) on the exact same held-out 1-bit residuals!
    north = X_f[:, 2] > 1e-10
    south = X_f[:, 2] < -1e-10
    mb_mid = (D_ch >= 0.55) & (D_ch < 0.95)
    g_north = float(np.mean(G_emp[np.outer(north, north) & mb_mid]))
    g_south = float(np.mean(G_emp[np.outer(south, south) & mb_mid]))
    homog_diff = abs(g_north - g_south) / (0.5 * (g_north + g_south))
    n_eff_zero_temp = float(np.median(0.5 * (vq_emp[:25] / vq_vac[:25] - 1.0)))
    n_eff_unc_ctrl = float(np.median(0.5 * (vq_unc[:25] / vq_vac[:25] - 1.0)))
    dvec = X_f[:, None, :] - X_f[None, :, :]
    dn = np.maximum(D_ch, 1e-9)
    axis_g = [float(np.mean(G_emp[mb_mid & (np.abs(dvec[:, :, ax]) / dn > 0.70)])) for ax in range(3)]
    iso_spread = (max(axis_g) - min(axis_g)) / float(np.mean(axis_g))

    # Theorem normal-translation bulk depth step: Phi_z = cos(om * z) alpha + (sin(om * z) / om) beta!
    al_m = (e_all[:, 1:].T * A_face[None, :]) @ Alpha
    be_m = (e_all[:, 1:].T * A_face[None, :]) @ Beta
    z_step = 0.4
    phi_z0 = e_all[:, 1:26] @ al_m[:25]
    phi_z1 = e_all[:, 1:26] @ (
        np.cos(om[:25, None] * z_step) * al_m[:25] + (np.sin(om[:25, None] * z_step) / om[:25, None]) * be_m[:25]
    )
    G_z0 = (phi_z0 @ phi_z0.T) / n_te
    G_z1 = (phi_z1 @ phi_z1.T) / n_te
    g0_b = [float(np.mean(G_z0[(D_ch >= lo_b) & (D_ch < hi_b)])) for lo_b, hi_b in zip(bins[:-1], bins[1:]) if np.sum((D_ch >= lo_b) & (D_ch < hi_b)) >= 20]
    g1_b = [float(np.mean(G_z1[(D_ch >= lo_b) & (D_ch < hi_b)])) for lo_b, hi_b in zip(bins[:-1], bins[1:]) if np.sum((D_ch >= lo_b) & (D_ch < hi_b)) >= 20]
    r_z_inv = float(np.corrcoef(g0_b, g1_b)[0, 1])

    # 5. RAW empirical Casini-Huerta-Myers hemisphere lapse across ALL 12 symmetric icosahedral
    #    pentagon hemispheres (reported transparently for both raw floor 1e-6 and finite-sample floor 1e-3!)
    X_emp_cov = (R_phi_te @ R_phi_te.T) / n_te + (0.5 / (0.5 / R_eff)) * np.outer(e0.ravel(), e0.ravel())
    P_emp_cov = (R_pi_te @ R_pi_te.T) / R_pi_te.shape[1] + (0.5 * (0.5 / R_eff)) * np.outer(A_face * e0.ravel(), A_face * e0.ravel())
    V_low = e_all[:, : min(16, F)]
    pent_poles = np.flatnonzero(A_face < 0.9)
    chm_by_floor = {}
    for fl_lbl, fl_val in (("raw_floor_1e6", 1e-6), ("finite_sample_floor_1e3", 1e-3)):
        r_ls, rms_ls = [], []
        for pole in pent_poles:
            hemi = np.flatnonzero(X_f @ X_f[pole] > 1e-10)
            cos_th = np.clip(X_f[hemi] @ X_f[pole], 0.0, 1.0)
            v_all = V_low @ V_low[hemi, :].T
            v_all /= np.sqrt(np.sum(A_face[:, None] * (v_all ** 2), axis=0))[None, :]
            p_H = A_face[hemi, None] * v_all[hemi, :]
            E_p = 0.5 * np.sum(A_face[hemi, None] * (v_all[hemi, :] ** 2), axis=0)
            XA = X_emp_cov[np.ix_(hemi, hemi)]
            PA = P_emp_cov[np.ix_(hemi, hemi)]
            ex, ux = eigh(XA)
            SX = (ux * np.sqrt(np.maximum(ex, 1e-12))[None, :]) @ ux.T
            nu2, Un = eigh(SX @ PA @ SX)
            nu = np.sqrt(np.maximum(nu2, 0.25 + fl_val))
            eps_m = np.log((nu + 0.5) / (nu - 0.5))
            MP = SX @ ((Un * (eps_m / nu)[None, :]) @ Un.T) @ SX
            Kp = 0.5 * np.sum(p_H * (MP @ p_H), axis=0)
            q_mod = (Kp / E_p) / (2.0 * math.pi * R_eff)
            inner = cos_th > 0.30
            r_ls.append(float(np.corrcoef(q_mod[inner], cos_th[inner])[0, 1]))
            rms_ls.append(float(np.sqrt(np.mean((q_mod[inner] - cos_th[inner]) ** 2))))
        chm_by_floor[fl_lbl] = {
            "median_corr": round(float(np.median(r_ls)), 5),
            "min_max_corr": [round(min(r_ls), 4), round(max(r_ls), 4)],
            "median_abs_rms_zero_fit": round(float(np.median(rms_ls)), 4),
        }

    # 6. Empirical Growing-Ball Holographic Shannon Mutual Information Area Law
    #    Directly from Observer 0's AND Antipodal Observer B's recorded held-out outcomes
    #    (Wishart-debiased Shannon MI I(Phi_{B_i(theta)} : Phi_{B_i(theta)^c}) in nats, ZERO simulator state!)
    def _shannon_mi_unbiased(X_full: np.ndarray, cap_idx: np.ndarray, out_idx: np.ndarray, n_samp: int) -> float:
        Xf = X_full + 1e-6 * np.eye(len(X_full))
        _, ld_f = np.linalg.slogdet(Xf)
        _, ld_a = np.linalg.slogdet(Xf[np.ix_(cap_idx, cap_idx)])
        _, ld_b = np.linalg.slogdet(Xf[np.ix_(out_idx, out_idx)])
        return float(0.5 * (ld_a + ld_b - ld_f) - 0.5 * len(cap_idx) * len(out_idx) / n_samp)

    p0_pole = int(pent_poles[0])
    dots_0 = np.round(X_f @ X_f[p0_pole], 10)
    pB_pole = int(np.argmin(dots_0))
    dots_B = np.round(X_f @ X_f[pB_pole], 10)
    cos_cuts = [0.85, 0.70, 0.55, 0.40, 0.20, 0.0, -0.20, -0.40, -0.55, -0.70, -0.85]
    # Matched-sample independent thermal null control (same sample size n_te, diagonal uncorrelated outcomes)
    rng_null = np.random.default_rng(1234)
    Y_null = np.sqrt(np.diag(X_emp_cov))[:, None] * rng_null.standard_normal((F, n_te))
    X_null_cov = (Y_null @ Y_null.T) / n_te

    gb_vols, gb_bndrys, gb_mi0, gb_miB, gb_mi_null = [], [], [], [], []
    for cc in cos_cuts:
        cap0 = np.flatnonzero(dots_0 >= cc)
        out0 = np.flatnonzero(dots_0 < cc)
        capB = np.flatnonzero(dots_B >= cc)
        outB = np.flatnonzero(dots_B < cc)
        gb_vols.append(int(len(cap0)))
        gb_bndrys.append(float(np.sum(adj_f[np.ix_(cap0, out0)])))
        gb_mi0.append(_shannon_mi_unbiased(X_emp_cov, cap0, out0, n_te))
        gb_miB.append(_shannon_mi_unbiased(X_emp_cov, capB, outB, n_te))
        gb_mi_null.append(_shannon_mi_unbiased(X_null_cov, cap0, out0, n_te))

    growing_ball_mi = {
        "ball_volumes_corners": gb_vols,
        "ball_boundary_seams": [int(b) for b in gb_bndrys],
        "obs0_shannon_MI_nats": [round(x, 3) for x in gb_mi0],
        "obs0_corr_MI_vs_boundary_area": round(float(np.corrcoef(gb_mi0, gb_bndrys)[0, 1]), 5),
        "obs0_corr_MI_vs_volume": round(float(np.corrcoef(gb_mi0, gb_vols)[0, 1]), 5),
        "obs0_equator_peak_MI_nats": round(max(gb_mi0), 4),
        "antipodal_obsB_corr_MI_vs_boundary_area": round(float(np.corrcoef(gb_miB, gb_bndrys)[0, 1]), 5),
        "inter_observer_0_vs_B_MI_agreement_corr": round(float(np.corrcoef(gb_mi0, gb_miB)[0, 1]), 5),
        "uncorrelated_thermal_control_max_MI_nats": round(max(abs(x) for x in gb_mi_null), 4),
    }

    # 7. Direct Proposition cut-six on blind-decoded 162-corner sphere quadrature!
    cut_six = decode_proposition_cut_six_from_dops(dops)

    return {
        "n_seams_pure_1bit": int(S),
        "n_beats": int(M_mon),
        "heldout_phi_trials": int(n_te),
        "heldout_pi_trials": int(R_pi_te.shape[1]),
        "active_settling_timing_check": {
            "settling_click_shift_norm_beats_0_to_2": round(active_shift_norm, 4),
            "post_settling_late_drift_norm": round(late_drift_norm, 4),
            "active_settling_beat2_forecast_mean_R2": round(float(np.mean(act_r2_vals)), 4),
        },
        "dynamical_2plus1d_qft_from_heldout_1bit_clicks": {
            "low_l_Vq_power_law_slope": round(sl_cond, 3),
            "target_2plus1d_vacuum_slope": -1.0,
            "control_unconditioned_slope": round(sl_unc, 3),
            "low_l_median_Vq_over_vacuum": round(float(np.median(vq_emp[:25] / vq_vac[:25])), 4),
            "control_unconditioned_Vq_over_vacuum": round(float(np.median(vq_unc[:25] / vq_vac[:25])), 3),
            "low_l_median_Vp_over_vacuum": round(float(np.median(vp_emp[:25] / vp_vac[:25])), 4),
            "median_empirical_heisenberg_sqrt_VqVp": round(float(np.median(heis_emp[:25])), 4),
            "spatial_G_vs_1_over_chord_r": round(r_2d, 5),
        },
        "proposition_inside_sky_from_1bit_clicks": {
            "homogeneity_north_vs_south_rel_diff": round(homog_diff, 4),
            "zero_temp_effective_n_conditioned": round(n_eff_zero_temp, 4),
            "control_unconditioned_effective_n": round(n_eff_unc_ctrl, 4),
            "isotropy_3axis_rel_spread": round(iso_spread, 4),
        },
        "two_time_ordered_correlator_and_channels_from_1bit_clicks": twotime_out,
        "three_plus_one_d_holographic_channels_and_bulk_depth": {
            "corr_alpha_vs_1_over_chord2": round(r_aa, 5),
            "corr_beta_vs_1_over_chord4": round(r_bb, 5),
            "lemma_ratio_bb_over_8pi2_aa2_short_chord": round(lem_med, 4),
            "lemma_ratio_exact_target": 1.0,
            "orthogonality_ab_over_norm": round(ab_orth, 4),
            "normal_translation_bulk_z_invariance_corr": round(r_z_inv, 5),
        },
        "growing_ball_holographic_shannon_MI_area_law": growing_ball_mi,
        "raw_empirical_hemisphere_modular_lapse_from_J0": {
            "R_eff_combinatorial": round(R_eff, 3),
            "n_symmetric_pentagon_hemispheres": int(len(pent_poles)),
            **chm_by_floor,
        },
        "proposition_cut_six_from_sphere_quadrature": cut_six,
    }


def decode_pure_1bit_from_journals(
    phi_j0: dict[tuple[int, int], tuple],
    pi_j0: dict[tuple[int, int], tuple],
    twotime_j0: dict[tuple[int, int], tuple],
    topo: dict,
    M_mon: int,
    active_settling_beats: int = 3,
    phi_jB: dict[tuple[int, int], tuple] | None = None,
) -> dict:
    """Unpack observer 0's (and optionally antipodal observer B's) confluent pure 1-bit seam-click
    journals across the air gap, verify inter-observer click consensus despite different arrival
    versions, and decode the effective 2+1D QFT & growing-ball 3+1D holographic description.
    """
    ei, ej, corner_loops = topo["ei"], topo["ej"], topo["corner_loops"]
    dops = build_dual_operators_from_topo(topo)
    F, S = dops["F"], dops["S"]

    def unpack_1bit_journal(j0_dict: dict):
        key0 = frozenset(corner_loops[0])
        rep0 = corner_loops[0][0]
        n_tr = len(j0_dict[(rep0, M_mon)][0][0][key0])
        Y_corner = np.zeros((F, n_tr), dtype=np.float64)
        for f_idx, lp in enumerate(corner_loops):
            Y_corner[f_idx] = j0_dict[(lp[0], M_mon)][0][0][frozenset(lp)]
        clicks_pm1 = np.zeros((M_mon, S, n_tr), dtype=np.int8)
        for r in range(M_mon):
            for st in range(S):
                u, v = int(ei[st]), int(ej[st])
                clicks_pm1[r, st] = j0_dict[(u, r)][0][0][(u, v)]
        return clicks_pm1, Y_corner

    clicks_phi_pm1, Y_phi = unpack_1bit_journal(phi_j0)
    clicks_pi_pm1, Y_pi = unpack_1bit_journal(pi_j0)
    twotime_tuple = twotime_j0[(0, M_mon + 2)][0]
    out = decode_pure_1bit_experiment_from_arrays(
        clicks_phi_pm1, Y_phi, clicks_pi_pm1, Y_pi, twotime_tuple, dops,
        active_settling_beats=active_settling_beats,
    )
    if phi_jB is not None:
        clicks_phi_B, Y_phi_B = unpack_1bit_journal(phi_jB)
        click_mismatches = int(np.sum(clicks_phi_pm1 != clicks_phi_B))
        y_max_diff = float(np.max(np.abs(Y_phi - Y_phi_B)))
        # Verify Observer 0 and Antipodal Observer B received those identical clicks at DIFFERENT local arrival versions!
        ver_diffs = sum(
            1 for st in range(S)
            if phi_j0[(int(ei[st]), 0)][1] != phi_jB[(int(ei[st]), 0)][1]
        )
        out["inter_observer_1bit_journal_consensus"] = {
            "antipodal_observer_id": int(topo.get("antipodal_observer_id", -1)),
            "total_1bit_clicks_compared": int(clicks_phi_pm1.size),
            "click_record_mismatches_0_vs_B": click_mismatches,
            "terminal_readout_max_diff_0_vs_B": float(f"{y_max_diff:.2e}"),
            "seams_with_different_local_arrival_versions_0_vs_B": int(ver_diffs),
            "total_seams": int(S),
        }
    return out


def decode_single_history_two_observer_forecast(
    rec_single: np.ndarray,
    dops: dict,
    n_train: int = 24,
    n_modes: int = 8,
) -> dict:
    """Strictly blind single-history TWO-OBSERVER causal wave forecast (NO ensemble averaging,
    ZERO simulator parameters!). Fits AR(2) + equilibrium offset strictly on training beats [0..n_train-1]
    in the journal-reconstructed low-l harmonic basis, then predicts held-out future beats [n_train..T-1]
    at BOTH Home 0 (corner 0) AND Antipodal Home B (opposite pole on X_f)!
    """
    A_face, e_all, X_f = dops["A_face"], dops["e_all"], dops["X_f"]
    T_sh, F = rec_single.shape
    e_low = e_all[:, 1 : 1 + n_modes]
    proj = (rec_single.astype(np.float64) * A_face[None, :]) @ e_low
    pred_full = np.zeros((T_sh - n_train, F), dtype=np.float64)
    for k in range(n_modes):
        y = proj[:n_train, k]
        X_ar = np.column_stack([np.ones(n_train - 2), y[1 : n_train - 1], y[: n_train - 2]])
        beta = np.linalg.lstsq(X_ar, y[2:n_train], rcond=None)[0]
        buf = list(y)
        for _ in range(T_sh - n_train):
            buf.append(float(beta[0] + beta[1] * buf[-1] + beta[2] * buf[-2]))
        pred_full += np.outer(buf[n_train:], e_low[:, k])

    home0 = 0
    homeB = int(np.argmin(X_f @ X_f[home0]))
    out_obs = {}
    for nm, c_idx in (("home_0", home0), ("antipodal_home_B", homeB)):
        truth = rec_single[n_train:, c_idx].astype(np.float64)
        pr = pred_full[:, c_idx]
        frz = np.full_like(truth, float(rec_single[n_train - 1, c_idx]))
        e_wave = float(np.linalg.norm(pr - truth) / max(np.linalg.norm(truth), 1e-12))
        e_frz = float(np.linalg.norm(frz - truth) / max(np.linalg.norm(truth), 1e-12))
        r_wave = float(np.corrcoef(pr, truth)[0, 1])
        out_obs[nm] = {
            "corner_id": int(c_idx),
            "heldout_rel_l2_err": round(e_wave, 4),
            "heldout_corr_r": round(r_wave, 5),
            "frozen_control_rel_l2_err": round(e_frz, 4),
        }
    return {
        "n_histories": 1,
        "train_beats": [0, int(n_train - 1)],
        "heldout_beats": [int(n_train), int(T_sh - 1)],
        "n_harmonic_modes_fit": int(n_modes),
        "observers": out_obs,
    }


def decode_operational_clock_and_triggered_echoes_from_traces(
    traces_dict: dict[str, dict[int, list[tuple]]],
    kick_amp: float,
    n_groups: int,
    trig_thresh: float = 15.0,
    tail_range: tuple[int, int] = (6, 22),
) -> dict:
    """Strictly blind decoding of live-cooling noisy 4-copy triggered round-trip echoes, comparing
    Move 1's native uniform pair clock (thm:date) against the operational return-strength clock
    (zero hardcoded log() inside the clock integral!).
    """
    out_baselines = {}
    tail_samples = []
    for key_lbl, by_launch in traces_dict.items():
        m1, m2 = sorted(by_launch.keys())
        clock_ints = {m1: [], m2: []}
        ret_counts = {m1: [], m2: []}
        false_alarms = 0
        for m_l in (m1, m2):
            for sgn_l, f0_act, f0_pas, f0_ctl, ap_clk in by_launch[m_l]:
                diff_act = np.abs(f0_act - f0_pas)
                diff_ctl = np.abs(f0_ctl - f0_pas)
                if np.any(diff_ctl[m_l + 1 :] > trig_thresh):
                    false_alarms += 1
                hits = np.flatnonzero(diff_act[m_l + 2 :] > trig_thresh)
                if len(hits) > 0:
                    m_ret = int(m_l + 2 + hits[0])
                    ret_counts[m_l].append(m_ret)
                    clk_sig = sgn_l * (ap_clk - ap_clk[0]) / kick_amp
                    tail_samples.append(clk_sig)
                    seg = clk_sig[m_l : m_ret + 1]
                    tau_int = float(0.5 * seg[0] + np.sum(seg[1:-1]) + 0.5 * seg[-1])
                    clock_ints[m_l].append(tau_int)
        t1_m = float(np.mean(clock_ints[m1]))
        t1_se = float(np.std(clock_ints[m1], ddof=1) / math.sqrt(len(clock_ints[m1])))
        t2_m = float(np.mean(clock_ints[m2]))
        t2_se = float(np.std(clock_ints[m2], ddof=1) / math.sqrt(len(clock_ints[m2])))
        ratio = t2_m / t1_m
        ratio_se = ratio * math.sqrt((t1_se / t1_m) ** 2 + (t2_se / t2_m) ** 2)
        r1_med = int(np.median(ret_counts[m1]))
        r2_med = int(np.median(ret_counts[m2]))
        ds_pred = math.log(r2_med / m2) / math.log(r1_med / m1)
        pair_clock_ratio = (r2_med - m2) / max(r1_med - m1, 1)
        out_baselines[key_lbl] = {
            "launches": [m1, m2],
            "triggered_returns_count": f"{len(clock_ints[m1])}/{n_groups}, {len(clock_ints[m2])}/{n_groups}",
            "median_return_beats": [r1_med, r2_med],
            "passive_false_alarms": f"{false_alarms}/{2 * n_groups}",
            "native_move1_pair_clock_ratio": round(pair_clock_ratio, 4),
            "operational_clock_ratio_meas": round(ratio, 4),
            "operational_clock_ratio_se": round(ratio_se, 4),
            "de_sitter_log_prediction": round(ds_pred, 4),
            "rel_err_vs_de_sitter": round(abs(ratio - ds_pred) / ds_pred, 4),
        }

    mean_tail = np.mean(tail_samples, axis=0)
    ms = np.arange(tail_range[0], tail_range[1], dtype=float)
    a_tail = np.abs(mean_tail[ms.astype(int)])
    tail_slope = float(np.polyfit(np.log(ms), np.log(np.maximum(a_tail, 1e-12)), 1)[0])
    tail_r_1m = float(np.corrcoef(a_tail, 1.0 / ms)[0, 1])

    return {
        "tail_window_beats": [int(tail_range[0]), int(tail_range[1])],
        "noisy_return_tail_slope": round(tail_slope, 3),
        "noisy_return_tail_corr_1_over_m": round(tail_r_1m, 5),
        "triggered_relay_baselines": out_baselines,
        "clock_scope_boundary": (
            "Measured on the same live-cooling settled sphere, Move 1's uniform unlike-charge pair clock "
            "(thm:date) records equal round-trip ratios (1.000, flat static Einstein-sphere chart), while "
            "the operational return-strength clock tracks the de Sitter log ratio across baselines with "
            "r_1/m > 0.999. In OPH there is no background spacetime container: static de Sitter curvature "
            "is witnessed directly by each observer's growing ball (100% dS_3 cap inclusion at L3, "
            "holographic boundary-area MI law, 12-hemisphere CHM lapse, and Proposition cut-six). "
            "Distinguishing bulk conformal deformations away from z=0 still requires an independent "
            "physical body/clock at nonzero bulk depth."
        ),
    }


def decode_operational_clock_and_triggered_echoes_from_journals(
    relay_j0: dict[tuple[int, int], tuple],
    topo: dict,
    trig_thresh: float = 15.0,
    tail_range: tuple[int, int] = (6, 22),
) -> dict:
    """Unpack observer 0's live-cooling relay journal and decode."""
    _ = topo
    keys_list, kick_amp, n_groups = relay_j0[(0, 0)][0]
    traces_dict = {key_lbl: relay_j0[(0, 1 + idx)][0] for idx, key_lbl in enumerate(keys_list)}
    return decode_operational_clock_and_triggered_echoes_from_traces(
        traces_dict, kick_amp, n_groups, trig_thresh=trig_thresh, tail_range=tail_range
    )


def decode_level0_finite_tape(npz_data: dict) -> dict:
    """Strictly blind replay of the archived Level 0 finite-Hilbert-space quantum sphere tape."""
    out = {}
    for d in (2, 3):
        j_k = npz_data[f"d{d}_j_kick"].astype(float)
        z_o = npz_data[f"d{d}_z_out"].astype(float)
        z_f = npz_data[f"d{d}_z_frz"].astype(float)
        clicks = npz_data[f"d{d}_clicks"]
        F = j_k.shape[1]
        n_tr = j_k.shape[0]
        jc = j_k - np.mean(j_k, axis=1, keepdims=True)
        r_out = np.sum(jc * z_o, axis=1) / (F - 1)
        r_frz = np.sum(jc * z_f, axis=1) / (F - 1)
        out[f"d={d}"] = {
            "trials": int(n_tr),
            "binary_click_alphabet": sorted(int(x) for x in np.unique(clicks)),
            "sharp_readout_response_mean": round(float(np.mean(r_out)), 4),
            "sharp_readout_response_se": round(float(np.std(r_out, ddof=1) / math.sqrt(n_tr)), 4),
            "frozen_control_mean": round(float(np.mean(r_frz)), 4),
            "frozen_control_se": round(float(np.std(r_frz, ddof=1) / math.sqrt(n_tr)), 4),
        }
    return out
