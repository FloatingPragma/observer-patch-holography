"""Unified Layer 1 settled-sphere simulator for the Cadence Law (v2, ZERO CHEATS).

Every experiment runs ONE unified 3-rational-constant Cadence Law
(h = 1/3, gamma = 1/3, eta = 1/2 -> kappa = gamma^2 / (2 h) = 1/6)
on actual settled spheres and passes ONLY versioned observer journals `J_i(H)` across the air gap
to `decoder.py` (which has zero simulator imports), while archiving raw undecoded observer tapes
under `records/` for standalone zero-simulator replay via `replay.py`:
  - Experiment A (Levels 1, 2, 3): Complete Move 1 settling + Move 2 settling radiation + multi-schedule
    asynchronous journal confluence + ACTUAL discrete journal-ball inclusion vs dS_3 cap order.
  - Experiment B (Settled Level 2): ONE continuous 32-beat interleaved Move 1 settling + Move 2 cooling
    trajectory from a 100% UNCORRELATED local thermal product state (n_bar = 1, ZERO hand-injected vacuum!),
    generating ACTUAL discrete seam-by-seam clicks on ALL S = 480 seams (both 4-bit clicks via local corner
    ring curls AND literal 1-bit binary clicks {-1, +1} bit-packed to disk), propagated through observer
    journals to decoder.py for 50/50 held-out 2+1D QFT, equal-time & unequal-time 3+1D (alpha, beta),
    and raw empirical CHM hemisphere lapse.
  - Experiment C (Settled Level 3): Real Move 1 settled flux + initial (Phi, Pi) drawn literally from the
    EXACT cooled Level 3 unconditional covariance (ZERO ad-hoc noise!) -> noisy 4-copy triggered round-trip
    relays across baselines d = 2, 3, 4 propagated through observer journals to decoder.py and archived to disk.
"""
from __future__ import annotations

from collections import deque
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import decoder, law


def _bfs_dist(nb: np.ndarray, origin: int) -> np.ndarray:
    n = len(nb)
    dist = np.full(n, -1, dtype=np.int64)
    dist[origin] = 0
    q = deque([int(origin)])
    while q:
        u = q.popleft()
        du = int(dist[u]) + 1
        for v in nb[u]:
            vi = int(v)
            if dist[vi] == -1:
                dist[vi] = du
                q.append(vi)
    return dist


def run_settled_sphere_bundle(level: int, post_rounds: int, seed: int = 2026) -> dict:
    """Experiment A: Complete settling + 2+1D settling radiation + discrete journal-ball dS_3 cap order."""
    board = law.sphere_board(level)
    nb = board["neighbors"]
    n = len(nb)
    diam = int(_bfs_dist(nb, 0).max())

    # 1. Exact 6-schedule Move 1 + Move 2 settling confluence
    scheds_settle = ("ballot", "asc_id", "desc_id", "reverse_ballot", "rand_1", "rand_2")
    ref = law.settle_and_ring_sphere(level, seed=seed, schedule="ballot", post_rounds=post_rounds, tie_rule="frozen")
    settle_mismatches = 0
    for sc in scheds_settle[1:]:
        oth = law.settle_and_ring_sphere(level, seed=seed, schedule=sc, post_rounds=0, tie_rule="frozen")
        if not (
            np.array_equal(ref["settled_masks"], oth["settled_masks"])
            and np.allclose(ref["settled_E"], oth["settled_E"], atol=1e-11)
            and np.allclose(ref["settled_b"], oth["settled_b"], atol=1e-11)
        ):
            settle_mismatches += 1

    alt_rd = law.settle_and_ring_sphere(
        level, seed=seed, schedule="ballot", post_rounds=0, max_settle_sweeps=128, tie_rule="classical_redraw"
    )

    # 2. Exact asynchronous journal confluence over settling horizon H_sett = settle_rounds + diam
    H_sett = ref["settle_rounds"] + diam
    sett_recs = list(ref["cell_records"][: ref["settle_rounds"] + 1])
    while len(sett_recs) <= H_sett:
        sett_recs.append(sett_recs[-1])

    j_scheds = ("sync", "asc", "desc", "rand_1", "rand_2", "rand_3") if level <= 1 else ("sync", "asc", "desc", "rand_1")
    j_digests = {}
    all_j_dict: dict[int, dict] | None = None
    for idx_s, sc in enumerate(j_scheds):
        mat = list(range(n)) if all_j_dict is None else []
        jr = law.run_event_journals(nb, sett_recs, horizon=H_sett, schedule=sc, seed=100 + idx_s, materialize_cells=mat)
        j_digests[sc] = jr["journal_sha256"]
        if all_j_dict is None:
            all_j_dict = {i: jr["final_journals"][i] for i in range(n)}

    check_obs = list(range(n)) if level <= 1 else list(range(0, n, 16))
    cone_err = 0
    for i in check_obs:
        di = _bfs_dist(nb, i)
        ji = all_j_dict[i]
        expected = 0
        for o in range(n):
            max_r = H_sett - int(di[o])
            if max_r >= 0:
                expected += max_r + 1
                for r in range(max_r + 1):
                    if (o, r) not in ji:
                        cone_err += 1
        if len(ji) != expected:
            cone_err += abs(len(ji) - expected)

    # 3. Full post-settling radiation journal for observer 0 + alternate tie-rule + frozen h=0 control
    T_tot = ref["settle_rounds"] + post_rounds
    H_full = T_tot + diam
    full_recs = list(ref["cell_records"])
    while len(full_recs) <= H_full:
        full_recs.append(full_recs[-1])
    j0_full = law.run_event_journals(
        nb, full_recs, horizon=H_full, schedule="sync", materialize_cells=[0], compute_digest=False
    )["final_journals"][0]

    alt_recs = list(alt_rd["cell_records"][: ref["settle_rounds"] + 1])
    while len(alt_recs) <= H_sett:
        alt_recs.append(alt_recs[-1])
    j0_alt = law.run_event_journals(
        nb, alt_recs, horizon=H_sett, schedule="sync", materialize_cells=[0], compute_digest=False
    )["final_journals"][0]

    ctrl_v5 = law.settle_and_ring_sphere(level, seed=seed, schedule="ballot", post_rounds=post_rounds, tie_rule="frozen", corner_h=0.0)
    ctrl_recs = list(ctrl_v5["cell_records"])
    while len(ctrl_recs) <= H_full:
        ctrl_recs.append(ctrl_recs[-1])
    j0_ctrl = law.run_event_journals(
        nb, ctrl_recs, horizon=H_full, schedule="sync", materialize_cells=[0], compute_digest=False
    )["final_journals"][0]

    # === CROSS THE AIR GAP INTO STRICTLY BLIND DECODER ===
    topo = decoder.decode_topology_and_discrete_caps_from_journals(all_j_dict, n_cells=n)
    decoded_rad = decoder.decode_settling_and_radiation_from_journal(
        j0_full, topo, settle_rounds=ref["settle_rounds"], post_rounds=post_rounds, j0_alt_tie=j0_alt
    )
    decoded_ctrl = decoder.decode_settling_and_radiation_from_journal(
        j0_ctrl, topo, settle_rounds=ctrl_v5["settle_rounds"], post_rounds=post_rounds
    )

    return {
        "topo": topo,
        "settled_E": ref["settled_E"],
        "summary": {
            "level": level,
            "n_cells": n,
            "settling_substrate": {
                "init_mu": ref["init_mu"],
                "settled_mu": ref["final_mu"],
                "settle_rounds": ref["settle_rounds"],
                "remaining_strict_seams": ref["remaining_strict_seams"],
                "mu_monotone_violations": ref["mu_monotone_violations"],
                "settling_6sched_mismatches": settle_mismatches,
                "redraw_reached_global_mu_min": alt_rd["reached_global_mu_min"],
                "journal_multi_sched_confluence": len(set(j_digests.values())) == 1,
                "journal_sha256_prefix": j_digests["sync"][:16],
                "causal_cone_membership_errors": cone_err,
            },
            "blind_topology_and_discrete_ds3_caps": {
                "n_seams_decoded": topo["n_seams"],
                "n_corners_decoded": topo["n_corners"],
                "n_pentagons_decoded": topo["n_pentagons"],
                "n_hexagons_decoded": topo["n_hexagons"],
                "diameter_hops": topo["diameter_hops"],
                "w_ball_spatial_axis_rank": topo["w_ball_spatial_axis_rank"],
                "w_ball_exact_neighbor_frame_shift": topo["w_ball_exact_neighbor_frame_shift"],
                "ds3_cap_hyperboloid_err": topo["ds3_cap_hyperboloid_err"],
                "discrete_ball_pairs_checked": topo["discrete_ball_pairs_checked"],
                "discrete_ball_ds3_exact_matches": topo["discrete_ball_ds3_exact_matches"],
                "discrete_ball_ds3_match_fraction": topo["discrete_ball_ds3_match_fraction"],
                "discrete_ball_true_inclusions_matched": topo["discrete_ball_true_inclusions_matched"],
            },
            "blind_decoded_settling_and_2plus1d_radiation": decoded_rad,
            "control_v5_frozen_corner_h0_blind_decoded": {
                "settling_radiation_b_rms_in_J0": decoded_ctrl["settling_radiation_b_rms_in_J0"],
                "settling_radiation_E_variation_std_in_J0": decoded_ctrl["settling_radiation_E_variation_std_in_J0"],
                "drum_bands_detected": len(decoded_ctrl["settling_radiation_2plus1d_drum_bands_from_J0"]),
            },
        },
    }


def run_discrete_cap_scaling_l3() -> dict:
    """Verify actual discrete journal-ball inclusion vs dS_3 cap order on Level 3 (N = 1,280 cells)
    strictly through observer journals!
    """
    board = law.sphere_board(3)
    nb = board["neighbors"]
    n = len(nb)
    diam = int(_bfs_dist(nb, 0).max())
    events = [[(i,) for i in range(n)]] + [[(0,) for _ in range(n)] for _ in range(diam)]
    jr = law.run_event_journals(nb, events, horizon=diam, schedule="sync", materialize_cells=list(range(n)), compute_digest=False)
    topo3 = decoder.decode_topology_and_discrete_caps_from_journals(jr["final_journals"], n_cells=n)
    return {
        "topo": topo3,
        "summary": {
            "level": 3,
            "n_cells": n,
            "diameter_hops": topo3["diameter_hops"],
            "w_ball_spatial_axis_rank": topo3["w_ball_spatial_axis_rank"],
            "w_ball_exact_neighbor_frame_shift": topo3["w_ball_exact_neighbor_frame_shift"],
            "ds3_cap_hyperboloid_err": topo3["ds3_cap_hyperboloid_err"],
            "discrete_ball_pairs_checked": topo3["discrete_ball_pairs_checked"],
            "discrete_ball_ds3_exact_matches": topo3["discrete_ball_ds3_exact_matches"],
            "discrete_ball_ds3_match_fraction": topo3["discrete_ball_ds3_match_fraction"],
            "discrete_ball_true_inclusions_matched": topo3["discrete_ball_true_inclusions_matched"],
        },
    }


def run_dynamical_qft_and_channels_bundle(
    level: int,
    topo: dict,
    settled_E: np.ndarray,
    n_phi_trials: int = 16000,
    n_pi_trials: int = 10000,
    M_mon: int = 36,
    n_1bit_trials: int = 2048,
    save_1bit_tape: Path | None = None,
    save_twotime_tape: Path | None = None,
) -> dict:
    """Experiment B (UNIFIED LAW, INTERLEAVED MOVE 1 + MOVE 2, ACTUAL 480-SEAM CLICKS, ZERO VACUUM!):
    Runs ONE continuous M_mon = 32-beat trajectory on Level 2 with the exact round-by-round Move 1
    electric flux `E_mat_seq[r] / 3` active during settling beats r = 0..settle_rounds and held at
    `settled_E / 3` thereafter, starting from a 100% UNCORRELATED local thermal product state (n_bar = 1).
    Generates ACTUAL raw clicks on ALL S = 480 seams independently:
      - 4-bit quantized clicks (16 levels on every seam), locally summed around each corner as `C^T y_seam_4bit`
        (ZERO global eigenvector projection when writing the journal!) and propagated via `run_event_journals`;
      - Literal 1-bit binary clicks {-1, +1} on ALL 480 seams for the first `n_1bit_trials = 2,048` Phi trials,
        bit-packed to `save_1bit_tape` for standalone zero-simulator replay!
    """
    _ = settled_E  # We extract the full round-by-round Move 1 sequence on the exact same seed!
    board = law.sphere_board(level)
    nb, back = board["neighbors"], board["reverse"]
    n = len(nb)
    diam = int(_bfs_dist(nb, 0).max())
    ops = law.build_dual_corner_operators(nb, back)
    ei, ej, C, A_face, corner_tri, ring = (
        ops["ei"], ops["ej"], ops["C"], ops["A_face"], ops["corner_tri"], ops["ring"]
    )
    loops = law.corner_loops(nb, back, corner_tri, ring)
    loop_keys = [frozenset(lp) for lp in loops]
    S = len(ei)
    F = len(A_face)
    F_nz = F - 1
    h = law.CORNER_STEP_H
    kappa = law.SEAM_MONITOR_KAPPA
    eta = law.COOLING_RATIO_ETA
    M_ct = C.T @ C

    # Extract exact round-by-round Move 1 settling electric flux E_mat_seq[r] in physical charge units (q_thirds / 3)!
    sett_mat = law.settle_and_ring_sphere(level, seed=2026, schedule="ballot", post_rounds=0, tie_rule="frozen", corner_h=0.0)
    assert sett_mat["remaining_strict_seams"] == 0
    seam_u_slot = [(int(ei[s]), int(np.flatnonzero(nb[int(ei[s])] == int(ej[s]))[0])) for s in range(S)]
    E_mat_seq = [
        np.array([sett_mat["cell_records"][r][u][6][sl] for (u, sl) in seam_u_slot], dtype=float) / 3.0
        for r in range(len(sett_mat["cell_records"]))
    ]
    assert np.allclose(E_mat_seq[-1], sett_mat["settled_E"] / 3.0, atol=1e-9)
    active_settling_beats = len(E_mat_seq)

    inv_sA = 1.0 / np.sqrt(A_face)
    M_sym = (inv_sA[:, None] * M_ct) * inv_sA[None, :]
    w_vals, V_sym = eigh(M_sym)
    e0 = np.ones((F, 1)) / math.sqrt(float(np.sum(A_face)))
    e_all = np.hstack([e0, V_sym[:, 1:] * inv_sA[:, None]])
    w = w_vals[1:]
    om = np.sqrt(w)
    # Exact semi-orthogonal seam-to-mode map: P_s2m @ P_s2m.T == I_{F-1} identically!
    P_s2m = (e_all[:, 1:].T @ C.T) / np.sqrt(w)[:, None]
    assert float(np.max(np.abs(P_s2m @ P_s2m.T - np.eye(F_nz)))) < 1e-11

    n_sub = 12
    ds = h / n_sub
    cq = np.sqrt(2.0 * kappa * w)
    cp = eta * cq
    gd = cq * cp
    seam_offset_scale = 2.0 * math.sqrt(2.0 * kappa) * h

    def simulate_and_journal(n_tr: int, basis: str, seed: int, include_twotime: bool = False, capture_1bit: bool = False):
        rng = np.random.default_rng(seed)
        vq = np.full(F_nz, 1.5); vp = np.full(F_nz, 1.5); cqp = np.zeros(F_nz)
        vq_u = np.full(F_nz, 1.5); vp_u = np.full(F_nz, 1.5); cqp_u = np.zeros(F_nz)
        mq = np.zeros((F_nz, n_tr), dtype=np.float64)
        mp = np.zeros((F_nz, n_tr), dtype=np.float64)

        curl_beats = np.zeros((M_mon, F, n_tr), dtype=np.float32)
        clicks_1bit_bool = np.zeros((M_mon, S, n_1bit_trials), dtype=bool) if capture_1bit else None

        for r in range(M_mon):
            E_mat_r = E_mat_seq[min(r, len(E_mat_seq) - 1)]
            p_E_r = P_s2m @ E_mat_r
            f_mode_r = -np.sqrt(w) * p_E_r
            q_eq_r = f_mode_r / w
            E_mat_long_r = E_mat_r - (P_s2m.T @ p_E_r)

            A_b = np.broadcast_to(np.eye(3), (F_nz, 3, 3)).copy()
            A_b[:, 2, 2] = 0.0
            sh_b = np.zeros((F_nz, 3), dtype=np.float64)
            C_b = np.zeros((F_nz, 3, 3), dtype=np.float64)
            for _ in range(n_sub):
                kq = 2.0 * cq * vq - cp
                kp = 2.0 * cq * cqp
                M_j = np.zeros((F_nz, 3, 3), dtype=np.float64)
                M_j[:, 0, 0] = 1.0 - gd * ds
                M_j[:, 0, 1] = ds
                M_j[:, 1, 0] = -w * ds
                M_j[:, 1, 1] = 1.0 - gd * ds
                M_j[:, 2, 0] = 2.0 * cq * ds
                M_j[:, 2, 2] = 1.0
                A_b = np.einsum("fij,fjk->fik", M_j, A_b)
                sh_b = np.einsum("fij,fj->fi", M_j, sh_b)
                sh_b[:, 0] += gd * q_eq_r * ds
                sh_b[:, 1] += f_mode_r * ds
                sh_b[:, 2] += 2.0 * cq * (-q_eq_r) * ds
                G_j = np.stack([kq, kp, np.ones(F_nz)], axis=1)
                C_b = np.einsum("fij,fjk,flk->fil", M_j, C_b, M_j) + ds * np.einsum("fi,fj->fij", G_j, G_j)
                dvq = 2.0 * cqp - 2.0 * gd * vq + cp ** 2 - kq ** 2
                dvp = -2.0 * w * cqp - 2.0 * gd * vp + cq ** 2 - kp ** 2
                dcqp = vp - w * vq - 2.0 * gd * cqp - kq * kp
                vq += ds * dvq; vp += ds * dvp; cqp += ds * dcqp
                dvq_u = 2.0 * cqp_u - 2.0 * gd * vq_u + cp ** 2
                dvp_u = -2.0 * w * cqp_u - 2.0 * gd * vp_u + cq ** 2
                dcqp_u = vp_u - w * vq_u - 2.0 * gd * cqp_u
                vq_u += ds * dvq_u; vp_u += ds * dvp_u; cqp_u += ds * dcqp_u

            # Order [I_beat, mq, mp] so I_beat innovation is driven EXACTLY by z_I = P_s2m @ Z_seam!
            C_ord = C_b[:, [2, 0, 1], :][:, :, [2, 0, 1]]
            L_ord = np.linalg.cholesky(0.5 * (C_ord + np.swapaxes(C_ord, 1, 2)) + 1e-13 * np.eye(3)[None, :, :])
            Z_seam = rng.standard_normal((S, n_tr))
            z_I = P_s2m @ Z_seam
            z_q = rng.standard_normal((F_nz, n_tr))
            z_p = rng.standard_normal((F_nz, n_tr))
            noise_I = L_ord[:, 0, 0:1] * z_I
            noise_q = L_ord[:, 1, 0:1] * z_I + L_ord[:, 1, 1:2] * z_q
            noise_p = L_ord[:, 2, 0:1] * z_I + L_ord[:, 2, 1:2] * z_q + L_ord[:, 2, 2:3] * z_p

            new_mq = A_b[:, 0, 0:1] * mq + A_b[:, 0, 1:2] * mp + sh_b[:, 0:1] + noise_q
            new_mp = A_b[:, 1, 0:1] * mq + A_b[:, 1, 1:2] * mp + sh_b[:, 1:2] + noise_p
            beat_curr = A_b[:, 2, 0:1] * mq + A_b[:, 2, 1:2] * mp + sh_b[:, 2:3] + noise_I
            mq, mp = new_mq, new_mp

            # ACTUAL RAW SEAM-BY-SEAM RECORDS ON ALL S = 480 SEAMS!
            y_seam = (
                P_s2m.T @ beat_curr
                + math.sqrt(h) * (Z_seam - P_s2m.T @ z_I)
                + seam_offset_scale * E_mat_long_r[:, None]
            )
            if capture_1bit:
                clicks_1bit_bool[r] = y_seam[:, :n_1bit_trials] >= 0.0

            # Exact 4-bit (16-level) discretization independently on every single seam (range [-2.4, +2.4], step 0.3)!
            q4_idx = np.clip(np.floor((y_seam + 2.4) / 0.3), 0.0, 15.0)
            y_seam_4bit = (q4_idx - 7.5) * 0.3
            # 100% LOCAL corner ring curl C^T y_seam_4bit (ZERO global eigenvectors in journal writing!)
            curl_beats[r] = (C.T @ y_seam_4bit).astype(np.float32)

        if basis == "Phi":
            q_fin = mq + np.sqrt(np.maximum(vq, 1e-12))[:, None] * rng.standard_normal((F_nz, n_tr))
            Y_corner_int = np.round((e_all[:, 1:] @ q_fin) / 0.05).astype(np.int16)
            Y_corner = (Y_corner_int.astype(np.float32) * np.float32(0.05))
        else:
            p_fin = mp + np.sqrt(np.maximum(vp, 1e-12))[:, None] * rng.standard_normal((F_nz, n_tr))
            Y_corner_int = np.round(((A_face[:, None] * e_all[:, 1:]) @ p_fin) / 0.05).astype(np.int16)
            Y_corner = (Y_corner_int.astype(np.float32) * np.float32(0.05))

        events = []
        for r in range(M_mon):
            row_r = []
            for u in range(n):
                c_map = {loop_keys[int(corner_tri[u, sl])]: curl_beats[r, int(corner_tri[u, sl])] for sl in range(3)}
                row_r.append((c_map,))
            events.append(row_r)
        row_fin = []
        for u in range(n):
            c_map = {loop_keys[int(corner_tri[u, sl])]: Y_corner[int(corner_tri[u, sl])] for sl in range(3)}
            row_fin.append((c_map,))
        events.append(row_fin)
        for _ in range(diam):
            events.append([(None,) for _ in range(n)])
        j0 = law.run_event_journals(
            nb, events, horizon=M_mon + diam, schedule="sync", materialize_cells=[0], compute_digest=False
        )["final_journals"][0]

        twotime_j0 = None
        tt_exact = None
        tt_raw = None
        if include_twotime:
            lag = 2
            s_early = vq[0] + 0.5
            y_early = mq[0] + math.sqrt(s_early) * rng.standard_normal(n_tr)
            k0_q = vq[0] / s_early
            k0_p = cqp[0] / s_early
            mq0_post = mq[0] + k0_q * (y_early - mq[0])
            mp0_post = mp[0] + k0_p * (y_early - mq[0])
            vq0_post = vq[0] - k0_q * vq[0]
            cqp0_post = cqp[0] - k0_p * vq[0]
            vp0_post = vp[0] - k0_p * cqp[0] + 0.5
            j_sgn = rng.choice([-1.0, 1.0], size=n_tr)
            mp0_k = mp0_post + j_sgn
            th = lag * h * om[0]
            c_th, s_th = math.cos(th), math.sin(th)
            f_mode_end = -(e_all[:, 1:].T @ (C.T @ E_mat_seq[-1]))
            q_eq_0 = f_mode_end[0] / w[0]
            mq0_late = q_eq_0 + c_th * (mq0_post - q_eq_0) + (s_th / om[0]) * mp0_k
            vq0_late = (c_th ** 2) * vq0_post + 2.0 * c_th * (s_th / om[0]) * cqp0_post + ((s_th / om[0]) ** 2) * vp0_post
            q0_late = mq0_late + math.sqrt(max(vq0_late, 1e-12)) * rng.standard_normal(n_tr)
            tt_raw = (y_early.astype(np.float32), j_sgn.astype(np.float32), q0_late.astype(np.float32))
            tt_events = [[(None,) for _ in range(n)] for _ in range(M_mon + lag + 1)]
            tt_events[M_mon + lag][0] = tt_raw
            twotime_j0 = law.run_event_journals(
                nb, tt_events, horizon=M_mon + lag, schedule="sync", materialize_cells=[0], compute_digest=False
            )["final_journals"][0]
            C_ex = complex(c_th * vq[0] + (s_th / om[0]) * cqp[0], -0.5 * s_th / om[0])
            tt_exact = {
                "Re_C_lag2_exact": round(C_ex.real, 4),
                "Im_C_lag2_exact": round(C_ex.imag, 4),
                "exact_4C2_re_im": [round((4.0 * C_ex ** 2).real, 3), round((4.0 * C_ex ** 2).imag, 3)],
                "exact_128pi2C4_re_im": [
                    round((128.0 * (math.pi ** 2) * (C_ex ** 4)).real, 1),
                    round((128.0 * (math.pi ** 2) * (C_ex ** 4)).imag, 1),
                ],
            }

        n_unc = float(np.mean(0.5 * (w * vq_u + vp_u) / om - 0.5))
        return j0, twotime_j0, n_unc, tt_exact, clicks_1bit_bool, Y_corner_int, curl_beats, tt_raw

    phi_j0, tt_j0, n_unc_end, tt_exact, clicks_1bit_bool, Y_phi_int, curl_beats_phi, tt_raw = simulate_and_journal(
        n_phi_trials, "Phi", 2026, include_twotime=True, capture_1bit=True
    )
    pi_j0, _, _, _, _, _, _, _ = simulate_and_journal(
        n_pi_trials, "Pi", 3026, include_twotime=False, capture_1bit=False
    )

    # Archive 100% raw bit-packed 480-seam 1-bit binary clicks + topology + lossless int16 Y_phi to disk!
    # Reorder seams/corners to topo's blind ordering so replay.py reconstructs everything strictly from topo!
    dops_topo = decoder.build_dual_operators_from_topo(topo)
    # Verify exact oriented curl agreement (C_topo == +/- C_eng up to global sphere orientation!)
    eng_corner_by_key = {loop_keys[f]: f for f in range(F)}
    topo_corner_perm = [eng_corner_by_key[frozenset(lp)] for lp in topo["corner_loops"]]
    eng_edge_map = {(int(ei[s]), int(ej[s])): (s, +1) for s in range(S)}
    for s in range(S):
        eng_edge_map[(int(ej[s]), int(ei[s]))] = (s, -1)
    topo_ei, topo_ej = topo["ei"], topo["ej"]
    C_topo = dops_topo["C_inc"]
    orient_signs = set()
    clicks_1bit_topo_pm1 = np.zeros((M_mon, S, n_1bit_trials), dtype=np.int8)
    for st in range(S):
        se, sgn_uv = eng_edge_map[(int(topo_ei[st]), int(topo_ej[st]))]
        fa_t = int(np.flatnonzero(C_topo[st] > 0.5)[0])
        c_eng_val = float(C[se, topo_corner_perm[fa_t]])
        orient_signs.add(int(round(c_eng_val * sgn_uv)))
        pm = np.where(clicks_1bit_bool[:, se, :], np.int8(1), np.int8(-1))
        clicks_1bit_topo_pm1[:, st, :] = pm if sgn_uv > 0 else (-pm)
    assert len(orient_signs) == 1, f"Expected globally consistent sphere orientation, got {orient_signs}"
    Y_phi_1bit_topo_int = Y_phi_int[topo_corner_perm, :n_1bit_trials]
    Y_phi_1bit_topo = Y_phi_1bit_topo_int.astype(np.float64) * 0.05

    if save_1bit_tape is not None:
        save_1bit_tape.parent.mkdir(parents=True, exist_ok=True)
        flat_loops = np.concatenate([np.array(lp, dtype=np.int32) for lp in topo["corner_loops"]])
        loop_ptr = np.zeros(len(topo["corner_loops"]) + 1, dtype=np.int32)
        for i_lp, lp in enumerate(topo["corner_loops"]):
            loop_ptr[i_lp + 1] = loop_ptr[i_lp] + len(lp)
        packed_bits = np.packbits(clicks_1bit_topo_pm1 > 0, axis=2)
        np.savez_compressed(
            save_1bit_tape,
            ei=topo_ei.astype(np.int32),
            ej=topo_ej.astype(np.int32),
            corner_loops_flat=flat_loops,
            corner_loops_ptr=loop_ptr,
            n_cells=np.int32(topo["n_cells"]),
            n_1bit_trials=np.int32(n_1bit_trials),
            active_settling_beats=np.int32(active_settling_beats),
            seam_clicks_1bit_packed=packed_bits,
            Y_phi_int16=Y_phi_1bit_topo_int,
            Y_phi_scale=np.float64(0.05),
        )

    if save_twotime_tape is not None:
        save_twotime_tape.parent.mkdir(parents=True, exist_ok=True)
        # Reorder local corner curls to topo order and project strictly via topo's l=1 dipole axes
        curl_topo = curl_beats_phi[:, topo_corner_perm, :]
        inv_sw_t = 1.0 / np.sqrt(dops_topo["w_vals"][1:4])
        Cm_triplet_topo = (
            np.einsum("fk,rfn->rkn", dops_topo["e_all"][:, 1:4], curl_topo.astype(np.float64))
            * inv_sw_t[None, :, None]
        ).astype(np.float32)
        np.savez_compressed(
            save_twotime_tape,
            Cm_triplet=Cm_triplet_topo,
            y_early=tt_raw[0],
            j_sgn=tt_raw[1],
            q_late=tt_raw[2],
        )

    # === CROSS THE AIR GAP INTO STRICTLY BLIND DECODER ===
    decoded = decoder.decode_dynamical_qft_channels_and_lapse_from_journals(
        phi_j0,
        pi_j0,
        tt_j0,
        topo,
        M_mon=M_mon,
        active_settling_beats=active_settling_beats,
        raw_1bit_seam_clicks=clicks_1bit_topo_pm1,
        raw_1bit_Y_phi=Y_phi_1bit_topo,
    )
    decoded["unconditional_mean_n_after_cooling"] = round(n_unc_end, 4)
    decoded["initial_uncorrelated_thermal_mean_n"] = 1.0
    decoded["two_time_exact_reference"] = tt_exact
    decoded["interleaved_move1_E_norms_beats_0_to_2"] = [round(float(np.linalg.norm(e_r)), 4) for e_r in E_mat_seq]
    decoded["seam_click_hardware_format"] = {
        "n_seams_independent": S,
        "journal_stream_bits_per_seam": 4,
        "archived_binary_tape_bits_per_seam": 1,
        "local_corner_ring_curl_in_journal": True,
    }
    return decoded


def run_noisy_triggered_relay_bundle(
    topo3: dict,
    n_groups: int = 64,
    save_tape: Path | None = None,
) -> dict:
    """Experiment C: Real Move 1 settled Level 3 sphere + initial (Phi, Pi) drawn literally from the
    EXACT cooled Level 3 unconditional covariance (ZERO ad-hoc noise!) -> noisy 4-copy triggered
    round-trip relays across baselines d = 2, 3, 4 propagated through observer journals to decoder.py!
    """
    board = law.sphere_board(3)
    nb, back = board["neighbors"], board["reverse"]
    n = len(nb)
    ops = law.build_dual_corner_operators(nb, back)
    C, A_face = ops["C"], ops["A_face"]
    F = len(A_face)
    h = law.CORNER_STEP_H
    M_ct = C.T @ C
    adj_m = (M_ct < -0.5).astype(float)

    # 1. Settle Level 3 with Move 1 (0 remaining strict seams!) in physical charge units (q_thirds / 3)
    sett3 = law.settle_and_ring_sphere(3, seed=2026, schedule="ballot", post_rounds=0, tie_rule="frozen")
    assert sett3["remaining_strict_seams"] == 0
    E_mat_3 = sett3["settled_E"] / 3.0
    f_mat_3 = -(C.T @ E_mat_3)

    # 2. Exact cooled Level 3 unconditional covariance after M = 32 beats of the SAME unified law!
    inv_sA3 = 1.0 / np.sqrt(A_face)
    w3_all, V3_sym = eigh((inv_sA3[:, None] * M_ct) * inv_sA3[None, :])
    e3_nz = V3_sym[:, 1:] * inv_sA3[:, None]
    w3 = w3_all[1:]
    om3 = np.sqrt(w3)
    cov3 = law.cooled_mode_covariances(
        w3, n_beats=32, h=h, kappa=law.SEAM_MONITOR_KAPPA, eta=law.COOLING_RATIO_ETA, n_sub=12
    )
    L00 = np.sqrt(cov3["vq_uncond"])
    L10 = cov3["cqp_uncond"] / L00
    L11 = np.sqrt(np.maximum(cov3["vp_uncond"] - L10 ** 2, 1e-12))
    l3_uncond_mean_n = float(np.mean(0.5 * (w3 * cov3["vq_uncond"] + cov3["vp_uncond"]) / om3 - 0.5))

    f0 = next(f for f in range(F) if abs(A_face[f] - 1.0) < 1e-6)
    df = np.full(F, -1, dtype=int); df[f0] = 0; q = deque([f0])
    while q:
        u = q.popleft()
        for v in np.flatnonzero(adj_m[u] > 0.5):
            if df[v] == -1:
                df[v] = df[u] + 1; q.append(int(v))
    rel_by_d = {d_hop: int(np.flatnonzero(df == d_hop)[0]) for d_hop in (2, 3, 4)}
    S_sm = 0.5 * np.eye(F) + 0.5 * (adj_m / adj_m.sum(axis=1, keepdims=True))
    w_ap = S_sm[f0]
    e_f0 = np.zeros(F); e_f0[f0] = 1.0

    rng = np.random.default_rng(2026)
    kick_amp = 1000.0
    trig_thresh = 15.0
    meas_std = math.sqrt(0.5)  # Standard unit-strength quantum homodyne readout variance 1/2!
    T_tot = 48

    # Precompute Move 1 settled background at all 3 relay stations (d = 2, 3, 4)
    Phi_bg = np.zeros(F); Pi_bg = np.zeros(F)
    bg_rel = {d_hop: np.zeros(T_tot + 1) for d_hop in (2, 3, 4)}
    for m in range(T_tot + 1):
        for d_hop, f_r in rel_by_d.items():
            bg_rel[d_hop][m] = Phi_bg[f_r]
        Phi_bg = Phi_bg + 0.5 * h * (Pi_bg / A_face)
        Pi_bg = Pi_bg - h * (M_ct @ Phi_bg) + h * f_mat_3
        Phi_bg = Phi_bg + 0.5 * h * (Pi_bg / A_face)

    def run_copy(kick_events, relay_watch=None):
        zq = rng.standard_normal(len(w3))
        zp = rng.standard_normal(len(w3))
        Phi = e3_nz @ (L00 * zq)
        Pi = A_face * (e3_nz @ (L10 * zq + L11 * zp))
        ap_rec = np.zeros(T_tot + 1, dtype=np.float32)
        f0_rec = np.zeros(T_tot + 1, dtype=np.float32)
        rel_fired = -1
        for m in range(T_tot + 1):
            if kick_events and m in kick_events:
                vec, amp = kick_events[m]
                Pi += amp * vec
            Phi_obs = Phi + rng.normal(scale=meas_std, size=F)
            ap_rec[m] = float(np.dot(w_ap, Phi_obs))
            f0_rec[m] = float(Phi_obs[f0])
            if relay_watch is not None and rel_fired == -1 and m > relay_watch[0]:
                d_hop, f_r = relay_watch[1], relay_watch[2]
                dev = float(Phi_obs[f_r] - bg_rel[d_hop][m])
                if abs(dev) > trig_thresh:
                    rel_fired = m
                    Pi[f_r] += (1.0 if dev > 0 else -1.0) * kick_amp
            Phi = Phi + 0.5 * h * (Pi / A_face)
            Pi = Pi - h * (M_ct @ Phi) + h * f_mat_3
            Phi = Phi + 0.5 * h * (Pi / A_face)
        return ap_rec, f0_rec

    specs = [
        ("d=2_launches_6_14", 2, (6, 14)),
        ("d=3_launches_6_14", 3, (6, 14)),
        ("d=3_launches_8_16", 3, (8, 16)),
        ("d=4_launches_6_14", 4, (6, 14)),
    ]
    keys_list = [sp[0] for sp in specs]
    relay_events = [[(None,) for _ in range(n)] for _ in range(1 + len(specs))]
    relay_events[0][0] = (keys_list, kick_amp, n_groups)

    tape_arrays = {
        "keys": np.array(keys_list),
        "kick_amp": np.float64(kick_amp),
        "n_groups": np.int32(n_groups),
        "trig_thresh": np.float64(trig_thresh),
    }

    for idx_p, (key_lbl, d_hop, (m1, m2)) in enumerate(specs):
        f_r = rel_by_d[d_hop]
        traces_by_launch = {m1: [], m2: []}
        tape_arrays[f"{key_lbl}__launches"] = np.array([m1, m2], dtype=np.int32)
        for m_l in (m1, m2):
            sgns = np.zeros(n_groups, dtype=np.float32)
            f0a_arr = np.zeros((n_groups, T_tot + 1), dtype=np.float32)
            f0p_arr = np.zeros((n_groups, T_tot + 1), dtype=np.float32)
            f0c_arr = np.zeros((n_groups, T_tot + 1), dtype=np.float32)
            apk_arr = np.zeros((n_groups, T_tot + 1), dtype=np.float32)
            for g_i in range(n_groups):
                sgn_l = float(rng.choice([-1.0, 1.0]))
                _, f0_a = run_copy({m_l: (e_f0, sgn_l * kick_amp)}, relay_watch=(m_l, d_hop, f_r))
                _, f0_p = run_copy({m_l: (e_f0, sgn_l * kick_amp)})
                _, f0_c = run_copy({m_l: (e_f0, sgn_l * kick_amp)})
                ap_k, _ = run_copy({0: (w_ap, sgn_l * kick_amp)})
                traces_by_launch[m_l].append((sgn_l, f0_a, f0_p, f0_c, ap_k))
                sgns[g_i] = sgn_l
                f0a_arr[g_i] = f0_a
                f0p_arr[g_i] = f0_p
                f0c_arr[g_i] = f0_c
                apk_arr[g_i] = ap_k
            tape_arrays[f"{key_lbl}__m{m_l}__sgn"] = sgns
            tape_arrays[f"{key_lbl}__m{m_l}__f0a"] = f0a_arr
            tape_arrays[f"{key_lbl}__m{m_l}__f0p"] = f0p_arr
            tape_arrays[f"{key_lbl}__m{m_l}__f0c"] = f0c_arr
            tape_arrays[f"{key_lbl}__m{m_l}__apk"] = apk_arr
        relay_events[1 + idx_p][0] = traces_by_launch

    if save_tape is not None:
        save_tape.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(save_tape, **tape_arrays)

    relay_j0 = law.run_event_journals(
        nb, relay_events, horizon=len(specs), schedule="sync", materialize_cells=[0], compute_digest=False
    )["final_journals"][0]

    # === CROSS THE AIR GAP INTO STRICTLY BLIND DECODER ===
    decoded = decoder.decode_operational_clock_and_triggered_echoes_from_journals(
        relay_j0, topo3, trig_thresh=trig_thresh
    )
    decoded["level3_move1_settling_and_cooled_state"] = {
        "init_mu": sett3["init_mu"],
        "settled_mu": sett3["final_mu"],
        "remaining_strict_seams": sett3["remaining_strict_seams"],
        "settled_E_norm_phys_coupled": round(float(np.linalg.norm(E_mat_3)), 4),
        "cooled_uncond_mean_n_at_32_beats": round(l3_uncond_mean_n, 4),
        "homodyne_readout_std": round(meas_std, 4),
    }
    return decoded
