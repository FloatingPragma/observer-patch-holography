"""Tests for the Phase Ledger Law (Links 1-4, live carrier checks, and controls)."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, schur
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.phase_ledger import evaluate_law, law, pipeline, search
from model.candidate_laws.reciprocal_seam_v5 import spheres

HERE = Path(__file__).resolve().parent


def test_intrinsic_spin_geometry_search_arms():
    for smooth in (False, True):
        g = search.load_intrinsic_sphere(2, use_yamabe=smooth)
        assert g["n"] == 320 and len(g["ei"]) == 480
        assert abs(g["cell_area"].sum() - 4 * math.pi) < 1e-12
        assert bool(np.ptp(g["cell_area"]) > 0) == smooth
        assert g["spin_check"]["herm_err"] < 1e-12
        assert g["spin_check"]["gauss_bonnet_err"] < 1e-10


def test_carrier_and_scorecard_current():
    result = evaluate_law.evaluate()
    for name, check in result["checks"].items():
        assert check["status"] == "pass", f"live check {name} failed: {check}"
    assert evaluate_law.main(["--check"]) == 0


def test_exterior_1024_and_weak16_cptp_and_fair_tie():
    audit = pipeline.run_carrier_audit()
    assert audit["exterior_1024_cptp_err"] < 1e-12
    assert audit["primary_49_cptp_max_err"] < 1e-12
    assert audit["weak_sector_16_cptp_err"] < 1e-12
    assert abs(audit["isolated_seam_cyclic_round_p_stay"] - 0.5) < 1e-6
    assert abs(audit["isolated_seam_cyclic_round_p_swap"] - 0.5) < 1e-6
    # Exercise the actual cyclic schedule as well as the two-state audit.
    # One isolated seam participates in just one of the three matchings.
    for active in range(3):
        layers = [[0] if i == active else [] for i in range(3)]
        unitary = law.build_seam_qca_unitary(2, np.array([0]), np.array([1]), layers)
        np.testing.assert_allclose(abs(unitary) ** 2, 0.5, atol=1e-12, rtol=0)


def test_link1_complete_settling_and_unified_cptp():
    l1 = pipeline.run_link1_complete_settling(levels=(1,))
    fr = l1["frozen_ties_complete_spheres"]["1"]
    assert fr["remaining_strict_seams"] == 0
    assert fr["mu_monotone_violations"] == 0
    assert fr["load_conserved"] and fr["charge_conserved"]
    assert fr["primary_6sched_mismatches"] == 0
    assert fr["final_post_settling_6sched_mismatches"] == 0

    rd = l1["classical_redraw_global_min_spheres"]["1"]
    assert rd["reached_global_mu_min"]
    assert rd["remaining_strict_seams"] == 0
    assert rd["multi_round_4sched_mismatches"] == 0

    mb = l1["unified_cptp_channel_many_body"]
    assert mb["cptp_completeness_err"] < 1e-12
    assert abs(mb["mu_t0"] - 5.0) < 1e-6
    assert abs(mb["mu_t40"] - 3.0) < 1e-6
    assert mb["p_double_t40"] < 1e-12
    assert mb["post_settling_purity_max_drift"] < 1e-9
    assert mb["post_settling_unitary_n3_oscillation_range"] > 0.3


def test_link2_repair_event_journals_and_law_sensitivity():
    l2 = pipeline.run_link2_repair_event_journals(levels=(1,))
    d1 = l2["1"]
    assert d1["exact_6schedule_confluence"]
    assert d1["causal_cone_membership_errors"] == 0
    assert d1["event_value_errors"] == 0
    assert d1["obs0_recovered_strict_repairs"] == d1["true_strict_repairs"]
    assert d1["obs0_recovered_tie_swaps"] == d1["true_tie_swaps"]
    assert d1["obs0_load_conserved"]
    assert d1["obs0_global_charge_balance_sum"] == 0
    assert d1["control_r0_initial_only_diffs_between_laws"] == 0
    assert d1["repair_event_journal_diffs_between_laws"] > 0


def test_link3_qca_ballistic_dirac_photon_and_g2():
    # Verify Level 1 & Level 2 QCA matter sector (fast, coordinate-free)
    th = law.TIE_HALF_ANGLE
    dt = 2.0 * th
    for L, min_area, min_focus in ((1, 0.96, 2.5), (2, 0.985, 3.2)):
        board = spheres.preparation(L)
        nb = board["neighbors"].astype(np.int64)
        back = board["reverse"].astype(np.int64)
        n = len(nb)
        ei, ej, layers = law.tait_three_matchings(nb, back)
        d0 = pipeline._bfs_dist(nb, 0)
        max_d = int(d0.max())

        # Three palindromic sweeps of five effective matchings each.
        cyclic = law.build_seam_qca_unitary(n, ei, ej, layers)
        if L == 2:
            assert np.max(np.abs(cyclic[d0 > 15, 0])) == 0
            assert np.max(np.abs(cyclic[d0 > 5, 0])) > 1e-8
        # Retain the single-pass (pi/8) comparison as a separate test.
        U = law.build_seam_qca_unitary(n, ei, ej, layers, theta_half=th)
        assert np.max(np.abs(U[d0 > 5, 0])) == 0
        assert float(np.linalg.norm(U.conj().T @ U - np.eye(n))) < 1e-11

        # Exact closed-shell Dirac sea N/2 - 3 and pure-graph-ball area law
        T_sch, Z_sch = schur(U, output="complex")
        w = -np.angle(np.diag(T_sch)) / dt
        neg = np.flatnonzero(w < 0.0)
        pos = np.flatnonzero(w > 0.0)
        assert len(neg) == n // 2 - 3
        C_vac = Z_sch[:, neg] @ Z_sch[:, neg].conj().T
        perims, ents = [], []
        for r in range(1, max_d):
            cap = np.flatnonzero(d0 <= r)
            if len(cap) < 4 or len(cap) > n - 4:
                continue
            in_cap = np.zeros(n, dtype=bool)
            in_cap[cap] = True
            perims.append(int(np.sum(in_cap[ei] != in_cap[ej])))
            ew = np.clip(np.linalg.eigvalsh(C_vac[np.ix_(cap, cap)]), 1e-15, 1.0 - 1e-15)
            ents.append(float(-np.sum(ew * np.log(ew) + (1.0 - ew) * np.log(1.0 - ew))))
        assert float(np.corrcoef(perims, ents)[0, 1]) > min_area

        # Ballistic QCA vs diffusive classical tie control
        n_steps = 15 if L == 1 else 28
        cur = np.zeros(n, dtype=complex)
        cur[0] = 1.0
        P_q = np.zeros((n_steps + 1, n))
        P_q[0] = np.abs(cur) ** 2
        cur_cl = np.zeros(n, dtype=float)
        cur_cl[0] = 1.0
        P_cl = np.zeros((n_steps + 1, n))
        P_cl[0] = cur_cl
        p_sw = math.sin(th) ** 2
        seq = list(layers) + list(reversed(layers))
        for t in range(1, n_steps + 1):
            cur = U @ cur
            P_q[t] = np.abs(cur) ** 2
            nxt = cur_cl.copy()
            for lay in seq:
                u, v = ei[lay], ej[lay]
                pu, pv = nxt[u].copy(), nxt[v].copy()
                nxt[u] = (1.0 - p_sw) * pu + p_sw * pv
                nxt[v] = p_sw * pu + (1.0 - p_sw) * pv
            cur_cl = nxt
            P_cl[t] = cur_cl

        anti = np.flatnonzero(d0 >= max_d - 1)
        equa = np.flatnonzero(d0 == max_d // 2)
        focus_q = float(np.max(P_q[:, anti].mean(axis=1)) / np.max(P_q[:, equa].mean(axis=1)))
        focus_cl = float(np.max(P_cl[:, anti].mean(axis=1)) / np.max(P_cl[:, equa].mean(axis=1)))
        assert focus_q > min_focus
        assert focus_cl < 0.25

        t_anti = int(np.argmax(P_q[:, anti].mean(axis=1)))
        t_early = np.arange(1, max(4, t_anti // 2 + 1), dtype=float)
        rms_q = 0.5 * float(np.polyfit(np.log(t_early), np.log([float(np.dot(P_q[int(t)], d0 ** 2)) for t in t_early]), 1)[0])
        rms_cl = 0.5 * float(np.polyfit(np.log(t_early), np.log([float(np.dot(P_cl[int(t)], d0 ** 2)) for t in t_early]), 1)[0])
        assert rms_q > 0.85
        assert rms_cl < 0.65

        if L == 2:
            # Coordinate-free 3+1D bulk photon J_0
            L_vals, L_vecs = eigh(pipeline._graph_laplacian(nb))
            U_pos, U_neg = Z_sch[:, pos], Z_sch[:, neg]
            dE = w[pos][:, None] - w[neg][None, :]
            M0 = U_pos.conj().T @ (L_vecs[:, 0:1] * U_neg)
            assert float(np.sum(M0.real ** 2 + M0.imag ** 2)) < 1e-20
            chi_l, k_l = [], []
            start = 1
            for ell in range(1, 6):
                cnt = 2 * ell + 1
                k_l.append(math.sqrt(float(np.mean(L_vals[start : start + cnt]))))
                acc = 0.0
                for col in range(start, start + cnt):
                    M = U_pos.conj().T @ (L_vecs[:, col : col + 1] * U_neg)
                    acc += float(np.sum(2.0 * (M.real ** 2 + M.imag ** 2) / dE))
                chi_l.append(acc / cnt)
                start += cnt
            assert float(np.corrcoef([1.0 / c for c in chi_l], [1.0 / k for k in k_l])[0, 1]) > 0.995

            # Coordinate-free monopole g = 2
            ops = law.build_dual_corner_operators(nb, back)
            ph1, err1 = pipeline._graph_monopole_phases(ops["C"], ops["A_face"], 1)
            ph2, err2 = pipeline._graph_monopole_phases(ops["C"], ops["A_face"], 2)
            assert max(err1, err2) < 1e-12
            e1 = -np.angle(np.diag(schur(law.build_seam_qca_unitary(n, ei, ej, layers, th, ph1), output="complex")[0])) / dt
            e2 = -np.angle(np.diag(schur(law.build_seam_qca_unitary(n, ei, ej, layers, th, ph2), output="complex")[0])) / dt
            i1 = np.argsort(np.abs(e1))
            z1 = e1[i1[:2]]
            gap1 = float(np.min(np.abs(e1[i1[2:]] - float(np.mean(z1)))))
            z2 = e2[np.argsort(np.abs(e2))[:4]]
            g_val = 2.0 * (1.0 - ((float(np.mean(z2)) - float(np.mean(z1))) ** 2) / (gap1 ** 2))
            assert abs(g_val - 2.0) < 1e-3


def test_link3_dual_corner_maxwell_wave_and_coupled_pentagon():
    # Dual-corner face step on Level 2
    board = spheres.preparation(2)
    nb = board["neighbors"].astype(np.int64)
    back = board["reverse"].astype(np.int64)
    ops = law.build_dual_corner_operators(nb, back)
    assert ops["dc_err"] < 1e-12
    C, D, A_face, ring, corner_tri, ei, ej = (
        ops["C"], ops["D"], ops["A_face"], ops["ring"], ops["corner_tri"], ops["ei"], ops["ej"]
    )
    f0 = int(corner_tri[0, 0])
    df = pipeline._corner_bfs_dist(corner_tri, len(ring), f0)
    max_df = int(df.max())
    d_seam = np.array([
        0.5 * sum(df[c] for c in (set(int(x) for x in corner_tri[ei[s]]) & set(int(x) for x in corner_tri[ej[s]])))
        for s in range(len(ei))
    ])
    E = np.zeros(len(ei))
    b = np.zeros(len(ring))
    b[f0] = 1.0
    Q0 = law.face_step_energy(E, b, C, A_face)
    E_hist = []
    for _ in range(38):
        E, b = law.corner_face_step(E, b, C, A_face)
        assert float(np.max(np.abs(D @ E))) < 1e-12
        assert abs(law.face_step_energy(E, b, C, A_face) - Q0) < 1e-12
        E_hist.append(E ** 2)
    E_hist = np.array(E_hist)
    anti_s = np.flatnonzero(d_seam >= max_df - 1.0)
    eq_s = np.flatnonzero((d_seam >= max_df // 2 - 0.5) & (d_seam <= max_df // 2 + 0.5))
    assert float(np.max(E_hist[:, anti_s].mean(axis=1)) / np.max(E_hist[:, eq_s].mean(axis=1))) > 3.0

    # Fast sparse verification of 1,260-dim coupled pentagon QCA
    q = law.build_coupled_pentagon_qca(level=2, g0=law.UNIFIED_GAUGE_G0, loop_cutoff=2)
    H_sp = csr_matrix(q["H"])
    cos_sp = csr_matrix(q["cos_Phi"])
    evals, ground = pipeline.pentagon_doublet(q)
    assert abs(evals[1] - evals[0]) < 1e-10
    assert float(evals[2] - evals[0]) > 0.01
    np.testing.assert_allclose(ground.conj().T @ ground, np.eye(2), atol=1e-12)
    np.testing.assert_allclose(H_sp @ ground, evals[0] * ground, atol=1e-12)

    # The kick singles out up modes. A solver's arbitrary doublet vector has
    # no reproducible polarization, so test each sector and the invariant mixture.
    n0_up = np.array([(m >> 0) & 1 for m in q["f_states"]], dtype=float)
    diag_K0 = np.tile(np.exp(1j * math.pi * n0_up), q["n_loop"])
    diag_O2 = np.tile(q["site_occ"][:, 2], q["n_loop"])
    deltas = []
    for psi0 in ground.T:
        assert float(np.real(psi0.conj() @ (cos_sp @ psi0))) > 0.7
        psi_k = diag_K0 * psi0
        assert abs(float(np.sum(np.abs(psi_k) ** 2 * diag_O2)) - float(np.sum(np.abs(psi0) ** 2 * diag_O2))) < 1e-12
        p0_t = expm_multiply(-1j * 2.4 * H_sp, psi0)
        pk_t = expm_multiply(-1j * 2.4 * H_sp, psi_k)
        deltas.append(float(np.sum(np.abs(pk_t) ** 2 * diag_O2)) - float(np.sum(np.abs(p0_t) ** 2 * diag_O2)))
    np.testing.assert_allclose(deltas, [-0.04933105, -0.36076560], atol=1e-7, rtol=0)
    assert abs(deltas[0]) < 0.2 < abs(deltas[1])
    assert abs(np.mean(deltas)) > 0.2

    audit = pipeline.run_pentagon_audit()
    np.testing.assert_allclose(audit["continuous_t2_4_delta_n2_by_sector"], deltas, atol=1e-8)
    assert audit["discrete_causal_peak_round"] == 7
    assert audit["discrete_causal_arrival_signal"] == 0.20702


def test_link4_intrinsic_rulers_and_cb_resolution():
    l4 = pipeline.run_link4_intrinsic_rulers_and_clock(level=2)
    g4 = l4["twelve_pentagon_qca_radar_geometry"]
    assert g4["corr_radar_vs_spectral_sphere"] > 0.95
    assert g4["rel_rms_curved_S3_dS4"] < g4["rel_rms_3d_flat"] < g4["rel_rms_2d_flat"]
    tr = l4["independent_two_ruler_crosscheck"]
    assert tr["corr_radar_chord_vs_correlation_ruler"] > 0.95
    assert tr["control_classical_fock_offdiag_corr"] == 0.0
    cb = l4["seven_observer_CB_ambiguity_resolution"]
    assert cb["unique_qca_radar_time_CB_rounds"] > 10.0
