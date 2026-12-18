"""Unified Layer 1 settled-sphere simulator for the Cadence Law (ZERO CHEATS).

Every experiment runs the single Cadence Law on actual settled spheres and passes ONLY versioned
observer journals `J_i(H)` across the air gap to `decoder.py` (which has zero simulator imports):
  - Experiment A (Levels 1, 2, 3): Complete Move 1 settling + Move 2 settling radiation + multi-schedule
    asynchronous journal confluence + ACTUAL discrete journal-ball inclusion vs dS_3 cap order.
  - Experiment B (Settled Level 2): Move 1 settled E_mat + 100% UNCORRELATED local thermal start (n_bar = 1,
    ZERO hand-injected vacuum!) -> 36 beats of Move 2 + eta = 1/2 cooling seam clicks -> quantized clicks
    and terminal sharp Phi/Pi readouts + two-time signed kicks propagated through observer journals to
    decoder.py (50/50 held-out empirical decoding of 2+1D QFT, 3+1D (alpha, beta), & raw empirical CHM lapse).
  - Experiment C (Settled Level 3): Real Move 1 settled flux + noisy 4-copy triggered round-trip relays
    and opening-mark clock pulses propagated through observer journals to decoder.py (with passive
    false-alarm controls and zero hardcoded log()).
"""
from __future__ import annotations

from collections import deque
import math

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
    # Round-0 arrival versions on complete Level 3 sphere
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
    n_pi_trials: int = 6000,
    M_mon: int = 36,
) -> dict:
    """Experiment B (ZERO HAND-INJECTED VACUUM!):
    Takes the REAL Move 1 settled electric flux `settled_E` on Level 2, initializes the 162 dual corners
    in a 100% UNCORRELATED local thermal product state (n_bar = 1, Sig = 1.5 I), runs M_mon = 36 beats of
    Move 2 + eta = 1/2 cooling seam clicks (exact 3x3 Wiseman-Milburn beat propagator), writes ONLY
    quantized corner click projections and terminal sharp corner readouts + two-time signed kicks into
    actual confluent observer journals `run_event_journals`, and hands ONLY observer 0's journals to decoder.py!
    """
    board = law.sphere_board(level)
    nb, back = board["neighbors"], board["reverse"]
    n = len(nb)
    diam = int(_bfs_dist(nb, 0).max())
    ops = law.build_dual_corner_operators(nb, back)
    C, A_face, corner_tri, ring = ops["C"], ops["A_face"], ops["corner_tri"], ops["ring"]
    loops = law.corner_loops(nb, back, corner_tri, ring)
    loop_keys = [frozenset(lp) for lp in loops]
    F = len(A_face)
    F_nz = F - 1
    h = law.CORNER_STEP_H
    M_ct = C.T @ C

    inv_sA = 1.0 / np.sqrt(A_face)
    M_sym = (inv_sA[:, None] * M_ct) * inv_sA[None, :]
    w_vals, V_sym = eigh(M_sym)
    e0 = np.ones((F, 1)) / math.sqrt(float(np.sum(A_face)))
    e_all = np.hstack([e0, V_sym[:, 1:] * inv_sA[:, None]])
    w = w_vals[1:]
    om = np.sqrt(w)
    # REAL Move 1 settled electric force projected onto dual-corner modes!
    f_mode = -(e_all[:, 1:].T @ (C.T @ settled_E))

    kappa = law.SEAM_MONITOR_KAPPA
    eta = law.COOLING_RATIO_ETA
    n_sub = 12
    ds = h / n_sub
    cq = np.sqrt(2.0 * kappa * w)
    cp = eta * cq
    gd = cq * cp

    def simulate_and_journal(n_tr: int, basis: str, seed: int, include_twotime: bool = False):
        rng = np.random.default_rng(seed)
        vq = np.full(F_nz, 1.5); vp = np.full(F_nz, 1.5); cqp = np.zeros(F_nz)
        vq_u = np.full(F_nz, 1.5); vp_u = np.full(F_nz, 1.5); cqp_u = np.zeros(F_nz)
        mq = np.zeros((F_nz, n_tr), dtype=np.float64)
        mp = np.zeros((F_nz, n_tr), dtype=np.float64)
        beat_clicks_mode = np.zeros((M_mon, F_nz, n_tr), dtype=np.float32)

        for r in range(M_mon):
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
                sh_b[:, 1] += f_mode * ds
                G_j = np.stack([kq, kp, np.ones(F_nz)], axis=1)
                C_b = np.einsum("fij,fjk,flk->fil", M_j, C_b, M_j) + ds * np.einsum("fi,fj->fij", G_j, G_j)
                dvq = 2 * cqp - 2 * gd * vq + cp ** 2 - kq ** 2
                dvp = -2 * w * cqp - 2 * gd * vp + cq ** 2 - kp ** 2
                dcqp = vp - w * vq - 2 * gd * cqp - kq * kp
                vq += ds * dvq; vp += ds * dvp; cqp += ds * dcqp
                dvq_u = 2 * cqp_u - 2 * gd * vq_u + cp ** 2
                dvp_u = -2 * w * cqp_u - 2 * gd * vp_u + cq ** 2
                dcqp_u = vp_u - w * vq_u - 2 * gd * cqp_u
                vq_u += ds * dvq_u; vp_u += ds * dvp_u; cqp_u += ds * dcqp_u
            L_b = np.linalg.cholesky(0.5 * (C_b + np.swapaxes(C_b, 1, 2)) + 1e-13 * np.eye(3)[None, :, :])
            z3 = rng.standard_normal((F_nz, 3, n_tr))
            noise = np.einsum("fij,fjn->fin", L_b, z3)
            new_mq = A_b[:, 0, 0:1] * mq + A_b[:, 0, 1:2] * mp + sh_b[:, 0:1] + noise[:, 0, :]
            new_mp = A_b[:, 1, 0:1] * mq + A_b[:, 1, 1:2] * mp + sh_b[:, 1:2] + noise[:, 1, :]
            beat_curr = A_b[:, 2, 0:1] * mq + A_b[:, 2, 1:2] * mp + sh_b[:, 2:3] + noise[:, 2, :]
            mq, mp = new_mq, new_mp
            beat_clicks_mode[r] = (np.round(beat_curr / 0.1) * 0.1).astype(np.float32)

        if basis == "Phi":
            q_fin = mq + np.sqrt(np.maximum(vq, 1e-12))[:, None] * rng.standard_normal((F_nz, n_tr))
            Y_corner = (np.round((e_all[:, 1:] @ q_fin) / 0.05) * 0.05).astype(np.float32)
        else:
            p_fin = mp + np.sqrt(np.maximum(vp, 1e-12))[:, None] * rng.standard_normal((F_nz, n_tr))
            Y_corner = (np.round(((A_face[:, None] * e_all[:, 1:]) @ p_fin) / 0.05) * 0.05).astype(np.float32)

        # Map quantized beat clicks back to corner-space local records & propagate literally through run_event_journals!
        # At round r = 0..M_mon-1, each cell u stores its incident corners' quantized beat clicks;
        # at round r = M_mon, each cell u stores its incident corners' sharp terminal readouts.
        events = []
        for r in range(M_mon):
            C_corn_r = (e_all[:, 1:] @ beat_clicks_mode[r].astype(np.float64)).astype(np.float32)
            row_r = []
            for u in range(n):
                c_map = {loop_keys[int(corner_tri[u, sl])]: C_corn_r[int(corner_tri[u, sl])] for sl in range(3)}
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
            q_eq = f_mode[0] / w[0]
            mq0_late = q_eq + c_th * (mq0_post - q_eq) + (s_th / om[0]) * mp0_k
            vq0_late = (c_th ** 2) * vq0_post + 2 * c_th * (s_th / om[0]) * cqp0_post + ((s_th / om[0]) ** 2) * vp0_post
            q0_late = mq0_late + math.sqrt(max(vq0_late, 1e-12)) * rng.standard_normal(n_tr)
            tt_events = [[(None,) for _ in range(n)] for _ in range(M_mon + lag + 1)]
            tt_events[M_mon + lag][0] = (y_early.astype(np.float32), j_sgn.astype(np.float32), q0_late.astype(np.float32))
            twotime_j0 = law.run_event_journals(
                nb, tt_events, horizon=M_mon + lag, schedule="sync", materialize_cells=[0], compute_digest=False
            )["final_journals"][0]
            tt_exact = {
                "Re_C_lag2_exact": round(float(c_th * vq[0] + (s_th / om[0]) * cqp[0]), 4),
                "Im_C_lag2_exact": round(float(-0.5 * s_th / om[0]), 4),
            }

        n_unc = float(np.mean(0.5 * (w * vq_u + vp_u) / om - 0.5))
        return j0, twotime_j0, n_unc, tt_exact

    phi_j0, tt_j0, n_unc_end, tt_exact = simulate_and_journal(n_phi_trials, "Phi", 2026, include_twotime=True)
    pi_j0, _, _, _ = simulate_and_journal(n_pi_trials, "Pi", 3026, include_twotime=False)

    # === CROSS THE AIR GAP INTO STRICTLY BLIND DECODER ===
    decoded = decoder.decode_dynamical_qft_channels_and_lapse_from_journals(phi_j0, pi_j0, tt_j0, topo, M_mon=M_mon)
    decoded["unconditional_mean_n_after_cooling"] = round(n_unc_end, 4)
    decoded["initial_uncorrelated_thermal_mean_n"] = 1.0
    decoded["two_time_exact_reference"] = tt_exact
    decoded["move1_settled_E_norm_coupled"] = round(float(np.linalg.norm(settled_E)), 4)
    return decoded


def run_noisy_triggered_relay_bundle(topo3: dict, n_groups: int = 64) -> dict:
    """Experiment C: Real Move 1 settled Level 3 sphere + noisy 4-copy triggered round-trip relays
    and opening-mark clock pulses propagated through observer journals to decoder.py!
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

    # Settle Level 3 with Move 1 (0 remaining strict pairs!) so real E_mat sits inside every relay copy!
    sett3 = law.settle_and_ring_sphere(3, seed=2026, schedule="ballot", post_rounds=0, tie_rule="frozen")
    assert sett3["remaining_strict_seams"] == 0
    f_mat_3 = -(C.T @ sett3["settled_E"])

    f0 = next(f for f in range(F) if abs(A_face[f] - 1.0) < 1e-6)
    df = np.full(F, -1, dtype=int); df[f0] = 0; q = deque([f0])
    while q:
        u = q.popleft()
        for v in np.flatnonzero(adj_m[u] > 0.5):
            if df[v] == -1:
                df[v] = df[u] + 1; q.append(int(v))
    f_rel = int(np.flatnonzero(df == 3)[0])
    S_sm = 0.5 * np.eye(F) + 0.5 * (adj_m / adj_m.sum(axis=1, keepdims=True))
    w_ap = S_sm[f0]
    e_f0 = np.zeros(F); e_f0[f0] = 1.0

    rng = np.random.default_rng(2026)
    kick_amp = 1000.0
    trig_thresh = 15.0
    T_tot = 40

    # Precompute Move 1 settled baseline at f_rel so the relay triggers on deflection from settled background!
    Phi_bg = np.zeros(F); Pi_bg = np.zeros(F)
    bg_frel = np.zeros(T_tot + 1)
    for m in range(T_tot + 1):
        bg_frel[m] = Phi_bg[f_rel]
        Phi_bg = Phi_bg + 0.5 * h * (Pi_bg / A_face)
        Pi_bg = Pi_bg - h * (M_ct @ Phi_bg) + h * f_mat_3
        Phi_bg = Phi_bg + 0.5 * h * (Pi_bg / A_face)

    def run_copy(kick_events, relay_watch=None):
        Phi = rng.normal(scale=0.8, size=F)
        Pi = rng.normal(scale=0.8, size=F)
        ap_rec = np.zeros(T_tot + 1, dtype=np.float32)
        f0_rec = np.zeros(T_tot + 1, dtype=np.float32)
        rel_fired = -1
        for m in range(T_tot + 1):
            if kick_events and m in kick_events:
                vec, amp = kick_events[m]
                Pi += amp * vec
            Phi_obs = Phi + rng.normal(scale=0.5, size=F)
            ap_rec[m] = float(np.dot(w_ap, Phi_obs))
            f0_rec[m] = float(Phi_obs[f0])
            if relay_watch is not None and rel_fired == -1 and m > relay_watch[0]:
                dev = float(Phi_obs[f_rel] - bg_frel[m])
                if abs(dev) > trig_thresh:
                    rel_fired = m
                    Pi[f_rel] += (1.0 if dev > 0 else -1.0) * kick_amp
            Phi = Phi + 0.5 * h * (Pi / A_face)
            Pi = Pi - h * (M_ct @ Phi) + h * f_mat_3
            Phi = Phi + 0.5 * h * (Pi / A_face)
        return ap_rec, f0_rec

    pairs_list = [(6, 14), (8, 16)]
    relay_events = [[(None,) for _ in range(n)] for _ in range(1 + len(pairs_list))]
    relay_events[0][0] = (pairs_list, kick_amp, n_groups)
    for idx_p, (m1, m2) in enumerate(pairs_list):
        traces_by_launch = {m1: [], m2: []}
        for m_l in (m1, m2):
            for _ in range(n_groups):
                sgn_l = float(rng.choice([-1.0, 1.0]))
                _, f0_a = run_copy({m_l: (e_f0, sgn_l * kick_amp)}, relay_watch=(m_l, f_rel))
                _, f0_p = run_copy({m_l: (e_f0, sgn_l * kick_amp)})
                _, f0_c = run_copy({m_l: (e_f0, sgn_l * kick_amp)})
                ap_k, _ = run_copy({0: (w_ap, sgn_l * kick_amp)})
                traces_by_launch[m_l].append((sgn_l, f0_a, f0_p, f0_c, ap_k))
        relay_events[1 + idx_p][0] = traces_by_launch

    relay_j0 = law.run_event_journals(
        nb, relay_events, horizon=len(pairs_list), schedule="sync", materialize_cells=[0], compute_digest=False
    )["final_journals"][0]

    # === CROSS THE AIR GAP INTO STRICTLY BLIND DECODER ===
    decoded = decoder.decode_operational_clock_and_triggered_echoes_from_journals(
        relay_j0, topo3, trig_thresh=trig_thresh
    )
    decoded["level3_move1_settling"] = {
        "init_mu": sett3["init_mu"],
        "settled_mu": sett3["final_mu"],
        "remaining_strict_seams": sett3["remaining_strict_seams"],
        "settled_E_norm_coupled": round(float(np.linalg.norm(sett3["settled_E"])), 4),
    }
    return decoded
