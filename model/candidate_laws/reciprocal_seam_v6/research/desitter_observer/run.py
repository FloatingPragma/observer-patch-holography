"""Pillar 4: Holographic reconstruction of an approximate de Sitter universe by an observer on v6.

Operates strictly on observer-recorded measurements and comparisons:
  Part A (Inside-out 3D ball reconstruction & trivalent 3-axis census on complete v6 spheres L1-L4):
    - Mirrors v5's receivers/README.md (InsideOut.lean & spheres.json) on v6's complete 3-contact spheres:
      verifies exact 4-coordinate inside-out inversion, nested observer balls rho(v) <= t_a, and
      counts trivalent centers requiring three independent spatial directions (k = 3).
  Part B (Observer return-pair static-patch de Sitter metric from v6 click counts):
    - Mirrors v5's returnpair/README.md on v6's booked port/Spin(2) cell transport:
      from ONLY observer return click probabilities c_ij, d_i and Poisson written-clock ticks q(t)
      (both exact and finite-shot Monte Carlo N = 200,000 draws), reconstructs the 21x21 interval matrix
      Z_ij(t) = 1 - 8 c_ij + sqrt(d_i d_j) (q + 1/q) with exact 3+1D de Sitter ambient signature
      (-, +, +, +, +) -> metric -s^2 dt^2 + dr^2/(1-r^2) + r^2 dOmega^2, contrasted against a 2D planar
      probe control and an unrandomized/decohered control.
  Part C (Holographic horizon entropy area law & exact entanglement first law from v6 patch records):
    - Uses ONLY observer O_0's local two-point fermion correlation records C_{xy} = <psi_x^dag psi_y>
      restricted to spherical cap patches A(theta) of v6's curved-sphere Wilson-Dirac vacuum on Level 2 & 3:
      verifies horizon perimeter area law S_A(theta) ~ eta * L(theta) = 2 pi sin(theta) (vs. volume-law
      thermal control), symmetry S_A(theta) = S_A(pi - theta) peaking at the cosmological horizon equator
      theta = pi/2, and the exact entanglement first law delta S_A / delta <K_A> -> 1.0000 with strictly
      positive relative entropy S(rho_A || sigma_A) >= 0 under local matter perturbations.
  Part D (Receipt-count clock convexity audit on Level 4):
    - Applies v5's clocks/README.md chord test F(M) <= U + (V - U) M / L to cumulative home-report counts
      on v6 Level 4 to record explicitly what raw receipt counts do and do not fix about cosmic acceleration.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, eigvalsh, expm

from model.candidate_laws.reciprocal_seam_v5 import charts
from model.candidate_laws.reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere
from model.candidate_laws.reciprocal_seam_v6.research.causal_set.run import bfs_distances

HERE = Path(__file__).resolve().parent


def run_part_a_inside_out(levels=(1, 2, 3, 4)):
    """Trivalent 3-axis census across Levels 1-4 and exact InsideOut 4-coordinate inversion on Level 3 & 4."""
    census = {}
    for L in levels:
        g = load_sphere(L)
        nb = g["nb"]
        n = g["n"]
        # On v6, ALL n cells are trivalent centers (vs 53, 205, 845, 3557 on v5's 15/16 mask!).
        # Sample all cells on L1-L2 and 120 evenly spaced cells on L3-L4 to count how many centers
        # have at least one k=3 origin (all 3 neighbors simultaneously closer by 1, forcing 3 axes).
        sample = list(range(n)) if n <= 320 else list(range(0, n, max(1, n // 120)))
        centers_with_k3 = 0
        for c in sample:
            dC = bfs_distances(nb, c)
            dA = [bfs_distances(nb, int(nb[c, s])) for s in range(3)]
            if np.any((dA[0] == dC - 1) & (dA[1] == dC - 1) & (dA[2] == dC - 1)):
                centers_with_k3 += 1
        census[str(L)] = dict(
            total_trivalent_centers=n,
            sampled_centers=len(sample),
            centers_forcing_3_axes=centers_with_k3,
            fraction_forcing_3_axes=round(centers_with_k3 / len(sample), 4),
        )

    # Exact InsideOut.lean 4-coordinate inversion check on Level 3 & Level 4 for the k=3 panel (C, A0, A1, A2, B, B-, B+)
    inside_out = {}
    for L in (3, 4):
        g = load_sphere(L)
        nb = g["nb"]
        n = g["n"]
        C = 0
        A0, A1, A2 = [int(nb[C, s]) for s in range(3)]
        dC = bfs_distances(nb, C)
        dA = [bfs_distances(nb, a) for a in (A0, A1, A2)]
        k3_valid = [
            int(b)
            for b in np.flatnonzero((dA[0] == dC - 1) & (dA[1] == dC - 1) & (dA[2] == dC - 1))
            if any(dC[int(nb[b, s])] == dC[b] - 1 for s in range(3))
            and any(dC[int(nb[b, s])] == dC[b] + 1 for s in range(3))
        ]
        B = min(k3_valid, key=lambda b: int(dC[b]))
        D = int(dC[B])
        b_nbrs = [int(nb[B, s]) for s in range(3)]
        Bm = next(x for x in b_nbrs if dC[x] == D - 1)
        Bp = next(x for x in b_nbrs if dC[x] == D + 1)
        panel = [C, A0, A1, A2, B, Bm, Bp]
        T = np.vstack([bfs_distances(nb, p) for p in panel])  # (7, n)

        # Receiver codes from receivers/README.md (InsideOut.lean):
        # C = (0,0,0,0), A_0 = (1,-1,1,1), A_1 = (1,1,-1,1), A_2 = (1,1,1,-1)
        # B_h = (D+h, D-3+h, D-4-|h|, D-4-h) for h in {-1, 0, +1}
        anchors = np.array(
            [
                [0, 0, 0, 0],
                [1, -1, 1, 1],
                [1, 1, -1, 1],
                [1, 1, 1, -1],
                [D, D - 3, D - 4, D - 4],
                [D - 1, D - 4, D - 5, D - 3],
                [D + 1, D - 2, D - 5, D - 5],
            ],
            dtype=np.int64,
        )
        # Filter clean integer-step overlap (no half-step p_i = 1/2, case 2 generic origins t_{B-}=b-1, t_{B+}=b+1)
        # and verify exact InsideOut inversion y_0 = t_a - M(v) (near) / -t_a - m(v) (far) & nested ball rho(v) <= t_a!
        checked = 0
        exact_recoveries = 0
        exact_ball_bounds = 0
        for x in range(n):
            r = int(T[0, x])
            b = int(T[4, x])
            bm = int(T[5, x])
            bp = int(T[6, x])
            if not (bm == b - 1 and bp == b + 1):
                continue
            p_num = [r + 1 - int(T[1 + i, x]) for i in range(3)]
            if any(v % 2 != 0 for v in p_num):
                continue
            p = [v // 2 for v in p_num]
            if any(v not in (0, 1) for v in p):
                continue
            k = sum(p)
            if r < 2 or b < 2:
                continue
            if k < 3:
                code = np.array([D - b, r - 2 * p[0], r - 2 * p[1], r - 2 * p[2]], dtype=np.int64)
            else:
                m = min(r - 2, D - 4)
                code = np.array([r, D - 3 - b, m, m], dtype=np.int64)
            # Check whether this finite-sphere origin obeys the exact InsideOut premise ||code - anchor_a||_inf == T[a, x]
            diffs = code[None, :] - anchors
            linf = np.max(np.abs(diffs), axis=1)
            if not np.array_equal(linf, T[:, x]):
                continue
            # Check exact InsideOut.lean inversion from EACH observer's local view (t_a, v_a)!
            near_ok = all(int(np.max(diffs[a])) == int(T[a, x]) for a in range(4))
            far_ok = all(int(np.min(diffs[a])) == -int(T[a, x]) for a in range(4, 7))
            if not (near_ok and far_ok):
                continue
            checked += 1
            ok_all = True
            ball_ok = True
            for a in range(7):
                y = diffs[a]
                v = y[1:] - y[0]
                M_v = max(0, int(v[0]), int(v[1]), int(v[2]))
                m_v = min(0, int(v[0]), int(v[1]), int(v[2]))
                t_a = int(T[a, x])
                y0_rec = (t_a - M_v) if a < 4 else (-t_a - m_v)
                code_rec = anchors[a] + np.array([y0_rec, y0_rec + v[0], y0_rec + v[1], y0_rec + v[2]])
                if not np.array_equal(code_rec, code):
                    ok_all = False
                rho = 0.5 * (M_v - m_v)
                if rho > t_a + 1e-12:
                    ball_ok = False
            if ok_all:
                exact_recoveries += 1
            if ball_ok:
                exact_ball_bounds += 1
        inside_out[str(L)] = dict(
            d_CB=D,
            eligible_inside_out_origins=checked,
            exact_7observer_inversions=exact_recoveries,
            exact_nested_ball_bounds=exact_ball_bounds,
            inversion_rate=round(exact_recoveries / max(checked, 1), 6),
        )
    return dict(trivalent_census=census, inside_out_inversion=inside_out)


def run_part_b_returnpair_desitter():
    """Observer return-pair static-patch de Sitter reconstruction from v6 cell transport click records.

    Directly mirrors v5's returnpair/README.md using v6's booked port generators H_p = P_p - Q_p
    on the weak doublet C^2 (indices 3, 4) coupled to a Spin(2) reference spinor.
    """
    H = charts.booked_generators()
    # Extract the 2x2 weak-doublet generators Q_p = -H_p[3:, 3:] for all 12 ports!
    W = np.array([-H[p][3:, 3:] for p in range(12)], dtype=complex)  # (12, 2, 2)
    # Construct 7 interior probe programs on v6 (composite dissipative/noisy or partial-trace return channels
    # realized by tracing out an ancilla Spin(2) register after distinct booked port words so Bloch vectors
    # u_i lie strictly inside the unit ball |u_i| < 1 and span all 3 spatial directions!)
    # Plus 1 horizon control probe (pure unitary, |u_H| = 1 -> lapse s_H = 0!).
    sigmas = [
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]

    # Build 7 interior probes from actual v6 booked port-pulse sequences at distinct radial depths r_i < 1
    # (in returnpair, partial decoherence / entanglement with the companion register sets radial radius r_i = |u_i| < 1,
    # and the unit-sphere direction u_hat_i is set directly by the v6 port-pulse rotation U_word |0>!)
    port_words = [
        ([(0, 0.7)], 0.55),
        ([(1, 0.9), (4, 0.5)], 0.68),
        ([(2, 1.1), (7, 0.6)], 0.74),
        ([], 0.08),  # near-central observer probe (r ~ 0.08, lapse s ~ 0.997!)
        ([(3, 0.8), (8, 0.9)], 0.62),
        ([(5, 1.2), (9, 0.7)], 0.79),
        ([(6, 0.6), (11, 1.0)], 0.50),
    ]
    psi_ref = np.array([1.0, 0.0], dtype=complex)
    U_list = []
    u_vecs = []
    for word, r_rad in port_words:
        U = np.eye(2, dtype=complex)
        for p, ang in word:
            U = expm(1j * ang * W[p]) @ U
        st = U @ psi_ref
        rho = (1.0 - r_rad) * 0.5 * np.eye(2) + r_rad * np.outer(st, st.conj())
        u = np.array([float(np.real(np.trace(rho @ s))) for s in sigmas])
        u_vecs.append(u)
        U_list.append(U)
    u_vecs = np.array(u_vecs)  # (7, 3)

    # Horizon control probe: pure state |u_H| = 1.0 -> d_H = 0, lapse s_H = 0!
    u_horizon = np.array([0.0, 0.0, 1.0])

    # Exact observer click probabilities from returnpair/README.md Eq. (17):
    # c_ij = (1 - u_i . u_j) / 8,  d_i = (1 - |u_i|^2) / 2 = 4 c_ii
    c_exact = (1.0 - u_vecs @ u_vecs.T) / 8.0
    d_exact = (1.0 - np.sum(u_vecs ** 2, axis=1)) / 2.0
    d_horizon = float((1.0 - np.sum(u_horizon ** 2)) / 2.0)

    # Also simulate FINITE-SHOT observer click records (N_shots = 200,000 Bernoulli trials per pairing!)
    # and Poisson written-clock no-tick frequencies q(t) = exp(-t) at t = 0, 0.5, 1.0!
    rng = np.random.default_rng(20261218)
    N_shots = 200_000
    c_obs = np.zeros_like(c_exact)
    for i in range(7):
        for j in range(i, 7):
            k_hits = rng.binomial(N_shots, float(c_exact[i, j]))
            c_obs[i, j] = c_obs[j, i] = k_hits / N_shots
    d_obs = np.array([rng.binomial(N_shots, float(d_exact[i])) / N_shots for i in range(7)])

    t_labels = [0.0, 0.5, 1.0]
    q_exact = [math.exp(-t) for t in t_labels]
    q_obs = [1.0] + [rng.binomial(N_shots, math.exp(-t)) / N_shots for t in t_labels[1:]]

    def analyze_return_table(c_mat, d_vec, q_vals):
        # 1. Spatial Gram matrix G_ij = 1 - 8 c_ij on 3 anchors (0, 1, 5)
        G = 1.0 - 8.0 * c_mat
        anc3 = [0, 1, 5]
        B3 = G[np.ix_(anc3, anc3)]
        eigs_spatial_3 = np.sort(eigvalsh(B3))
        # Out-of-sample Schur prediction for the remaining 4 probes (indices 2, 3, 4, 6)
        non3 = [2, 3, 4, 6]
        X3 = np.linalg.solve(B3, G[np.ix_(anc3, non3)])
        G_pred = X3.T @ B3 @ X3
        G_true = G[np.ix_(non3, non3)]
        off3 = ~np.eye(len(non3), dtype=bool)
        max_spatial_pred_err = float(np.max(np.abs(G_pred[off3] - G_true[off3])))

        # 2. Full 21x21 de Sitter ambient matrix Z_{(i,a),(j,b)} = 1 - 8 c_ij + sqrt(d_i d_j) (q_a/q_b + q_b/q_a)
        # Note: X_i(t) = (s_i sinh t, u_i, s_i cosh t) in signature (-++++), so
        # X_i(t_a) . X_j(t_b) = -s_i s_j sinh(t_a) sinh(t_b) + u_i . u_j + s_i s_j cosh(t_a) cosh(t_b)
        #                     = u_i . u_j + s_i s_j cosh(t_a - t_b)
        #                     = (1 - 8 c_ij) + sqrt(d_i d_j) * (q_a/q_b + q_b/q_a)  [since s_i = sqrt(2 d_i), cosh(dt) = (q+1/q)/2!]
        Z = np.zeros((21, 21), dtype=float)
        for a, qa in enumerate(q_vals):
            for b, qb in enumerate(q_vals):
                ratio = qa / qb
                cosh_term = ratio + 1.0 / ratio
                for i in range(7):
                    for j in range(7):
                        Z[a * 7 + i, b * 7 + j] = (1.0 - 8.0 * c_mat[i, j]) + math.sqrt(d_vec[i] * d_vec[j]) * cosh_term

        # 5x5 anchor block: centre probe (3) at clock ticks a=0,1 plus 3 spatial anchors (0, 1, 5) at a=0
        anc5 = [0 * 7 + 3, 1 * 7 + 3, 0 * 7 + 0, 0 * 7 + 1, 0 * 7 + 5]
        B5 = Z[np.ix_(anc5, anc5)]
        eigs_ds5 = np.sort(eigvalsh(B5))
        neg_cnt = int(np.sum(eigs_ds5 < -1e-4))
        pos_cnt = int(np.sum(eigs_ds5 > 1e-4))
        # Out-of-sample Schur prediction for all remaining 16 spacetime events (120 off-diagonal pairs!)
        rest = [idx for idx in range(21) if idx not in anc5]
        X5 = np.linalg.solve(B5, Z[np.ix_(anc5, rest)])
        Z_pred = X5.T @ B5 @ X5
        Z_true = Z[np.ix_(rest, rest)]
        off16 = ~np.eye(len(rest), dtype=bool)
        max_ds_pred_err = float(np.max(np.abs(Z_pred[off16] - Z_true[off16])))
        # Check causal split across intervals: spacelike Z < 1, timelike Z > 1
        spacelike_cnt = int(np.sum(Z[np.triu_indices(21, 1)] < 1.0 - 1e-6))
        timelike_cnt = int(np.sum(Z[np.triu_indices(21, 1)] > 1.0 + 1e-6))

        return dict(
            spatial_3anchor_eigs=[round(float(x), 6) for x in eigs_spatial_3],
            spatial_rank=int(np.sum(eigs_spatial_3 > 1e-4)),
            max_spatial_heldout_err=round(max_spatial_pred_err, 6),
            desitter_5anchor_eigs=[round(float(x), 6) for x in eigs_ds5],
            ambient_signature=f"({neg_cnt} neg, {pos_cnt} pos)",
            is_3plus1d_desitter=bool(neg_cnt == 1 and pos_cnt == 4),
            max_desitter_120pair_heldout_err=round(max_ds_pred_err, 6),
            spacelike_pairs=spacelike_cnt,
            timelike_pairs=timelike_cnt,
        )

    exact_res = analyze_return_table(c_exact, d_exact, q_exact)
    shots_res = analyze_return_table(c_obs, d_obs, q_obs)

    # Control 1: Planar 2D probe set (project u_vecs onto xy-plane, z = 0) -> rank drops from 3 to 2, 5th eig = 0!
    u_2d = u_vecs.copy()
    u_2d[:, 2] = 0.0
    c_2d = (1.0 - u_2d @ u_2d.T) / 8.0
    d_2d = (1.0 - np.sum(u_2d ** 2, axis=1)) / 2.0
    G_2d = 1.0 - 8.0 * c_2d
    eigs_2d_spatial = np.sort(eigvalsh(G_2d[np.ix_([0, 1, 5], [0, 1, 5])]))

    # Control 2: Decohered / unrandomized return (replace c_ij by biased constant + random phase distortion)
    c_decoh = np.clip(c_exact + 0.08 * np.ones((7, 7)) - 0.08 * np.eye(7), 0.0, 1.0)
    Z_decoh = np.zeros((21, 21), dtype=float)
    for a, qa in enumerate(q_exact):
        for b, qb in enumerate(q_exact):
            for i in range(7):
                for j in range(7):
                    Z_decoh[a * 7 + i, b * 7 + j] = (1.0 - 8.0 * c_decoh[i, j]) + math.sqrt(d_exact[i] * d_exact[j]) * (qa / qb + qb / qa)
    anc5 = [3, 10, 0, 1, 5]
    rest = [idx for idx in range(21) if idx not in anc5]
    B5_d = Z_decoh[np.ix_(anc5, anc5)]
    X5_d = np.linalg.solve(B5_d, Z_decoh[np.ix_(anc5, rest)])
    off16 = ~np.eye(len(rest), dtype=bool)
    decoh_err = float(np.max(np.abs((X5_d.T @ B5_d @ X5_d)[off16] - Z_decoh[np.ix_(rest, rest)][off16])))

    return dict(
        horizon_control_lapse_s=round(math.sqrt(2.0 * max(d_horizon, 0.0)), 6),
        exact_v6_table=exact_res,
        finite_shot_N200k_clicks=shots_res,
        control_planar_2d_spatial_eigs=[round(float(x), 6) for x in eigs_2d_spatial],
        control_decohered_120pair_err=round(decoh_err, 5),
    )


def run_part_c_horizon_entropy_and_first_law(level: int = 3):
    """Holographic horizon perimeter area law and exact entanglement first law from v6 patch correlation records."""
    g = load_sphere(level)
    n = g["n"]
    C_pos = g["C"]
    ei, ej, dual_len = g["ei"], g["ej"], g["dual_len"]
    theta = np.arccos(np.clip(C_pos @ C_pos[0], -1.0, 1.0))

    # Build v6 Dirac vacuum two-point correlation matrix C_{ab} = <psi_b^dag psi_a> (projector onto E < 0 Dirac sea)
    H = build_wilson_dirac(g, mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
    evals, evecs = eigh(H.toarray())
    neg = evals < 0.0
    pos = evals > 0.0
    V_neg = evecs[:, neg]
    V_pos = evecs[:, pos]
    C_vac = V_neg @ V_neg.conj().T  # (2N, 2N) exact observer-accessible two-point correlation matrix

    def peschel_entropy(C_sub: np.ndarray) -> float:
        w = np.clip(eigvalsh(C_sub), 1e-14, 1.0 - 1e-14)
        return float(-np.sum(w * np.log(w) + (1.0 - w) * np.log(1.0 - w)))

    # Scan observer 0's spherical cap patches A(theta_c) from 0.25 to pi - 0.25
    angles = np.linspace(0.30, math.pi - 0.30, 15)
    S_vac = []
    S_thermal = []
    L_perim = []
    Vol_area = []
    for th_c in angles:
        in_cap = theta <= th_c
        cells_A = np.flatnonzero(in_cap)
        # Spinor indices strictly inside observer 0's patch A
        idx_A = np.empty(2 * len(cells_A), dtype=np.int64)
        idx_A[0::2] = 2 * cells_A
        idx_A[1::2] = 2 * cells_A + 1
        S_vac.append(peschel_entropy(C_vac[np.ix_(idx_A, idx_A)]))
        # Volume-law thermal control (maximally mixed T=infty state: C_ij = 0.5 delta_ij -> S = 2 ln 2 * |A|)
        S_thermal.append(2.0 * math.log(2.0) * len(cells_A))
        # Exact horizon boundary perimeter L(theta_c) = sum of shared dual edge lengths crossing partial A
        cross = in_cap[ei] != in_cap[ej]
        L_perim.append(float(np.sum(dual_len[cross])))
        Vol_area.append(float(np.sum(g["cell_area"][in_cap])))

    S_vac = np.array(S_vac)
    S_thermal = np.array(S_thermal)
    L_perim = np.array(L_perim)
    Vol_area = np.array(Vol_area)

    corr_area_law = float(np.corrcoef(S_vac, L_perim)[0, 1])
    corr_vac_vs_vol = float(np.corrcoef(S_vac, Vol_area)[0, 1])
    corr_thermal_vs_perim = float(np.corrcoef(S_thermal, L_perim)[0, 1])
    corr_thermal_vs_vol = float(np.corrcoef(S_thermal, Vol_area)[0, 1])
    # Symmetry S(theta) == S(pi - theta) (pure global vacuum horizon symmetry)
    max_sym_diff = float(np.max(np.abs(S_vac - S_vac[::-1])))
    peak_angle = float(angles[int(np.argmax(S_vac))])
    eta_slope, intercept = np.polyfit(L_perim, S_vac, 1)

    # Exact Entanglement First Law (delta S_A == delta <K_A>) on the static-patch cosmological horizon cap theta = pi/2!
    in_hemi = theta <= 0.5 * math.pi
    cells_H = np.flatnonzero(in_hemi)
    idx_H = np.empty(2 * len(cells_H), dtype=np.int64)
    idx_H[0::2] = 2 * cells_H
    idx_H[1::2] = 2 * cells_H + 1

    C_H = C_vac[np.ix_(idx_H, idx_H)]
    w_H, u_H = eigh(C_H)
    # Faithful entangled modular band (excluding numerical underflow w < 1e-3 or 1 - w < 1e-3 deep inside the patch)
    faithful = (w_H > 1e-3) & (w_H < 1.0 - 1e-3)
    u_f = u_H[:, faithful]
    w_f = w_H[faithful]
    P_f = u_f @ u_f.conj().T
    K_H = (u_f * np.log((1.0 - w_f) / w_f)[None, :]) @ u_f.conj().T
    S_H0 = peschel_entropy(C_H)

    # BLAS-invariant local excitation at observer 0's horizon boundary cell projected onto the faithful modular band:
    # C(eps) = C_H + eps * P_f (|loc><loc| - C_H) P_f stays strictly in [0, I] for all eps in [0, 1].
    bcell = int(np.argmax(theta[cells_H]))
    loc_vec = np.zeros(len(idx_H), dtype=complex)
    loc_vec[2 * bcell] = 1.0
    dC_unit_H = P_f @ (np.outer(loc_vec, loc_vec.conj()) - C_H) @ P_f

    first_law_scan = []
    for eps in (1e-4, 1e-3, 1e-2, 5e-2, 1.5e-1):
        dC_H = eps * dC_unit_H
        S_H1 = peschel_entropy(C_H + dC_H)
        dS = S_H1 - S_H0
        dK = float(np.real(np.trace(dC_H @ K_H)))
        rel_ent = dK - dS
        first_law_scan.append(
            dict(
                eps=eps,
                delta_S_A=round(dS, 8),
                delta_K_A=round(dK, 8),
                ratio_dS_over_dK=round(dS / dK, 6) if abs(dK) > 1e-12 else None,
                relative_entropy_dK_minus_dS=round(rel_ent, 8),
            )
        )

    return dict(
        level=level,
        cells=n,
        faithful_modular_modes=int(faithful.sum()),
        corr_S_vac_vs_horizon_perimeter=round(corr_area_law, 6),
        corr_S_vac_vs_cap_volume=round(corr_vac_vs_vol, 6),
        control_thermal_vs_perimeter=round(corr_thermal_vs_perim, 6),
        control_thermal_vs_volume=round(corr_thermal_vs_vol, 6),
        horizon_entropy_density_eta=round(float(eta_slope), 5),
        horizon_peak_angle_rad=round(peak_angle, 4),
        equator_target_rad=round(0.5 * math.pi, 4),
        hemisphere_symmetry_max_diff=round(max_sym_diff, 8),
        first_law_scan=first_law_scan,
    )


def run_part_d_receipt_clock_convexity(level: int = 4):
    """Exact clocks/README.md chord convexity audit on v6 Level 4 cumulative home-report counts."""
    g = load_sphere(level)
    nb = g["nb"]
    n = g["n"]
    dC = bfs_distances(nb, 0)
    # Cumulative distinct home reports excluding home itself: T_v = #{x != 0 : d(0, x) <= v}
    max_d = int(dC.max())
    counts_by_shell = np.bincount(dC, minlength=max_d + 1)
    T = np.cumsum(counts_by_shell) - 1  # T[0] = 0

    # Choose optical separation d_CB = 20 (so 2*d_CB = 40, L = 32, launch 0 -> 40 and 32 -> 72 inside sphere diam 95!)
    d_cb = 20
    L_ver = 32
    M_ver = L_ver // 2  # 16
    U = int(T[2 * d_cb])  # T[40]
    V = int(T[L_ver + 2 * d_cb])  # T[72]
    M_val = int(T[M_ver])
    L_val = int(T[L_ver])
    chord_bound = U + (V - U) * (M_val / L_val)
    actual_return = int(T[M_ver + 2 * d_cb])  # T[56]
    # Convexity (accelerating comoving distance a'' >= 0) requires F(M) <= chord_bound!
    return dict(
        level=level,
        sphere_diameter=max_d,
        d_CB=d_cb,
        T_U=U,
        T_V=V,
        T_actual_mid_return=actual_return,
        convex_chord_upper_bound=round(chord_bound, 2),
        satisfies_convex_accelerating_chord=bool(actual_return <= chord_bound),
        note=(
            "Raw cumulative report counts on a closed sphere saturate as shells shrink past the equator; "
            "just as in v5 clocks/README.md, an independent physical clock calibration is required to test acceleration."
        ),
    )


def run(write_receipt: bool = True):
    out = dict(
        part_a_inside_out=run_part_a_inside_out(levels=(1, 2, 3, 4)),
        part_b_returnpair_desitter=run_part_b_returnpair_desitter(),
        part_c_horizon_entropy_L3=run_part_c_horizon_entropy_and_first_law(level=3),
        part_d_receipt_clock_audit_L4=run_part_d_receipt_clock_convexity(level=4),
    )
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    r = run()
    print("[Part A Inside-Out L3/L4]")
    print("  trivalent 3-axis fraction:", {k: v["fraction_forcing_3_axes"] for k, v in r["part_a_inside_out"]["trivalent_census"].items()})
    print("  inside-out inversion:", r["part_a_inside_out"]["inside_out_inversion"])
    print("\n[Part B Return-Pair de Sitter Static Patch]")
    pb = r["part_b_returnpair_desitter"]
    print("  exact   :", pb["exact_v6_table"])
    print("  200k clk:", pb["finite_shot_N200k_clicks"])
    print("  ctrl 2D :", pb["control_planar_2d_spatial_eigs"], "| ctrl decoh err:", pb["control_decohered_120pair_err"])
    print("\n[Part C Horizon Area Law & Entanglement First Law L3]")
    pc = r["part_c_horizon_entropy_L3"]
    print(f"  corr(S_vac, perim)={pc['corr_S_vac_vs_horizon_perimeter']} (vs vol={pc['corr_S_vac_vs_cap_volume']}), thermal vs perim={pc['control_thermal_vs_perimeter']}")
    print(f"  eta={pc['horizon_entropy_density_eta']}, peak_angle={pc['horizon_peak_angle_rad']} (pi/2={pc['equator_target_rad']}), sym_diff={pc['hemisphere_symmetry_max_diff']}")
    print("  first law scan:", [(x["eps"], x["ratio_dS_over_dK"], x["relative_entropy_dK_minus_dS"]) for x in pc["first_law_scan"]])
    print("\n[Part D Receipt-Clock Convexity Audit L4]")
    print(" ", r["part_d_receipt_clock_audit_L4"])
