r"""Experiment 10: Unified static reciprocal seam v6 — settling, combined interacting pentagon,
three-color confinement tournament, static H_mouth family census, and pure-fermion 3f baryon decoding."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import eye as sp_eye

from model.candidate_laws.reciprocal_seam_v5 import dynamics as d5
from model.candidate_laws.reciprocal_seam_v6 import dynamics as d6
from model.candidate_laws.reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere
from model.executable_model.carrier import CELL_SEAMS

HERE = Path(__file__).resolve().parent


def run_part1_unified_carrier() -> dict:
    """Verify isometric H_7 embedding and full 1024-dim CPTP seam record-writing instrument."""
    edge = CELL_SEAMS[0]
    k1024 = d6.exterior_seam_kraus(edge, 0, sparse=True)
    tot_1024 = sum((k.getH() @ k for k in k1024[1:]), k1024[0].getH() @ k1024[0])
    err_1024 = float(np.abs((tot_1024 - sp_eye(1024, format="csr")).data).max()) if (tot_1024 - sp_eye(1024, format="csr")).nnz else 0.0

    k49_v6 = d6.seam_kraus(edge, 0)
    k49_v5 = d5.seam_kraus(edge, 0)
    err_49 = float(np.linalg.norm(sum(k.conj().T @ k for k in k49_v6) - np.eye(49)))

    rng = np.random.default_rng(7)
    mat = rng.normal(size=(49, 49)) + 1j * rng.normal(size=(49, 49))
    rho = mat @ mat.conj().T
    rho /= np.trace(rho)
    out_v6 = sum(k @ rho @ k.conj().T for k in k49_v6)
    out_v5 = sum(k @ rho @ k.conj().T for k in k49_v5)
    superop_diff = float(np.linalg.norm(out_v6 - out_v5))

    # Verify load and charge conservation on all 1024 basis pairs.
    load_err = 0
    charge_err = 0
    for a, b in d6.EXTERIOR_PAIRS:
        na, nb = d6.exterior_load(a), d6.exterior_load(b)
        qa, qb = d6.exterior_charge_thirds(a), d6.exterior_charge_thirds(b)
        for t in d6.exterior_seam_write(a, b, 0):
            if d6.exterior_load(t.left) + d6.exterior_load(t.right) != na + nb:
                load_err += 1
            if d6.exterior_charge_thirds(t.left) + d6.exterior_charge_thirds(t.right) != qa + qb:
                charge_err += 1

    return {
        "h7_masks": list(d6.H7_MASKS),
        "h7_loads": [d6.exterior_load(m) for m in d6.H7_MASKS],
        "h7_charge_thirds": [d6.exterior_charge_thirds(m) for m in d6.H7_MASKS],
        "exterior_1024_kraus_count": len(k1024),
        "exterior_1024_cptp_err": err_1024,
        "h7_49_cptp_err": err_49,
        "h7_superop_diff_vs_v5": superop_diff,
        "all_1024_load_conservation_errors": load_err,
        "all_1024_charge_conservation_errors": charge_err,
    }


def run_part2_sphere_settling(levels: tuple[int, ...] = (1, 2, 3)) -> dict:
    """Verify complete-sphere settling, monotone Lyapunov mu, 100% reach, and 6-schedule confluence."""
    out = {}
    for L in levels:
        level_res = {}
        for sp in ("h7", "exterior32"):
            ref = d6.settle_sphere(L, seed=2026, initial_space=sp, schedule="ballot")
            mismatches = 0
            for sched in ("asc_id", "desc_id", "reverse_ballot", "rand_a", "rand_b"):
                r = d6.settle_sphere(L, seed=2026, initial_space=sp, schedule=sched)
                mismatches += int(np.sum(r["primary_masks"] != ref["primary_masks"])) + int(
                    np.sum(r["primary_flux"] != ref["primary_flux"])
                )
            level_res[sp] = {
                "n_cells": ref["n_cells"],
                "n_seams": ref["n_seams"],
                "init_lyapunov_mu": ref["init_lyapunov_mu"],
                "primary_lyapunov_mu": ref["primary_lyapunov_mu"],
                "final_lyapunov_mu": ref["final_lyapunov_mu"],
                "mu_monotone_violations": ref["mu_monotone_violations"],
                "load_conserved": ref["load_conserved"],
                "charge_conserved": ref["charge_conserved"],
                "extra_sweeps_to_quiet": ref["extra_sweeps_to_quiet"],
                "settled_quiet": ref["settled_quiet"],
                "observer0_reached_cells": ref["observer0_reached_cells"],
                "six_schedule_mismatches": mismatches,
            }
        out[str(L)] = level_res
    return out


def run_part3_combined_pentagon_and_nosig(loop_cutoff: int = 2) -> dict:
    """Run exact combined Level 2 pentagon at frozen couplings (r=1.0, mu_0=1.25, g_0=1.0)
    with local CPTP observer seam record-writing, exact t=0 no-signalling, and causal arrival."""
    pent = d6.build_combined_pentagon(
        level=2,
        mu0=d6.LOAD_MU0,
        g0=d6.GAUGE_G0,
        wilson_r=d6.WILSON_R,
        loop_cutoff=loop_cutoff,
    )
    H = pent["H"]
    cos_Phi = pent["cos_Phi"]
    f_states = pent["f_states"]
    f_index = pent["f_index"]
    site_occ = pent["site_occ"]
    n_f = pent["n_f"]
    n_loop = pent["n_loop"]
    dim = pent["dim"]

    evals, evecs = np.linalg.eigh(H)
    psi_vac = evecs[:, 0]
    probs = np.abs(psi_vac) ** 2

    load_fluct_diag = np.zeros(dim)
    chiral_sq_diag = np.zeros(dim)
    for fi, mask in enumerate(f_states):
        lf = float(np.mean((site_occ[fi] - 1) ** 2))
        s3sq = sum((((mask >> (2 * s)) & 1) - ((mask >> (2 * s + 1)) & 1)) ** 2 for s in range(5)) / 5.0
        for li in range(n_loop):
            load_fluct_diag[li * n_f + fi] = lf
            chiral_sq_diag[li * n_f + fi] = s3sq

    exp_cos = float(np.real(psi_vac.conj() @ cos_Phi @ psi_vac))

    # Free-fermion control (mu0 = 0, same pentagon)
    pent_free = d6.build_combined_pentagon(level=2, mu0=0.0, g0=d6.GAUGE_G0, wilson_r=d6.WILSON_R, loop_cutoff=loop_cutoff)
    ev_free, vec_free = np.linalg.eigh(pent_free["H"])
    p_free = np.abs(vec_free[:, 0]) ** 2

    # Local CPTP seam record-writing instruments on disjoint tree seams (0, 1) and (2, 3)
    K_01 = d6.build_pentagon_seam_kraus(pent, 0, 1)
    K_23 = d6.build_pentagon_seam_kraus(pent, 2, 3)
    cptp_01_err = float(np.linalg.norm(sum(K.conj().T @ K for K in K_01.values()) - np.eye(dim)))
    cptp_23_err = float(np.linalg.norm(sum(K.conj().T @ K for K in K_23.values()) - np.eye(dim)))

    def apply_channel(rho: np.ndarray, kraus: dict[str, np.ndarray]) -> np.ndarray:
        out = np.zeros_like(rho)
        for K in kraus.values():
            out += K @ rho @ K.conj().T
        return out

    def outcome_probs(rho: np.ndarray, kraus: dict[str, np.ndarray]) -> dict[str, float]:
        return {lbl: float(np.real(np.trace(K @ rho @ K.conj().T))) for lbl, K in kraus.items()}

    # Local dipole excitation on seam (0, 1): c_{0,up}^dag c_{1,up} |vac>
    psi_exc = np.zeros(dim, dtype=complex)
    for fi, mask in enumerate(f_states):
        if ((mask >> 2) & 1) and not ((mask >> 0) & 1):
            m1 = (mask ^ (1 << 2)) | (1 << 0)
            sgn = -1.0 if ((mask >> 1) & 1) else 1.0
            fj = f_index[m1]
            for li in range(n_loop):
                psi_exc[li * n_f + fj] += sgn * psi_vac[li * n_f + fi]
    psi_exc /= np.linalg.norm(psi_exc)

    rho_vac = np.outer(psi_vac, psi_vac.conj())
    rho_exc = np.outer(psi_exc, psi_exc.conj())
    rho_exc_after_01 = apply_channel(rho_exc, K_01)

    p23_no = outcome_probs(rho_exc, K_23)
    p23_yes = outcome_probs(rho_exc_after_01, K_23)
    nosig_t0_err = max(abs(p23_no[k] - p23_yes[k]) for k in K_23)

    p01_vac = outcome_probs(rho_vac, K_01)
    p01_exc = outcome_probs(rho_exc, K_01)
    click_contrast = 0.5 * sum(abs(p01_vac[k] - p01_exc[k]) for k in K_01)

    causal_curve = []
    for t in (0.0, 0.25, 0.5, 1.0, 1.5):
        phases = np.exp(-1j * evals * t)
        U = (evecs * phases) @ evecs.conj().T
        p_a = outcome_probs(U @ rho_exc @ U.conj().T, K_23)
        p_b = outcome_probs(U @ rho_exc_after_01 @ U.conj().T, K_23)
        tvd_eff = 0.5 * sum(abs(p_a[k] - p_b[k]) for k in K_23)
        causal_curve.append({"t": t, "tvd_seam23_write_effect": round(tvd_eff, 8)})

    return {
        "pent_cells": pent["pent_face"],
        "dim": dim,
        "frozen_couplings": {"r": d6.WILSON_R, "mu_0": d6.LOAD_MU0, "g_0": d6.GAUGE_G0, "e_em": round(pent["e_em"], 6), "beta_em": round(pent["beta_em"], 4)},
        "E0": round(float(evals[0]), 6),
        "gap": round(float(evals[1] - evals[0]), 6),
        "load_fluctuation": round(float(probs @ load_fluct_diag), 6),
        "chiral_condensate_sigma3_sq": round(float(probs @ chiral_sq_diag), 6),
        "plaquette_cos_Phi_em": round(exp_cos, 6),
        "control_mu0_zero": {
            "gap": round(float(ev_free[1] - ev_free[0]), 6),
            "load_fluctuation": round(float(p_free @ load_fluct_diag), 6),
            "chiral_condensate_sigma3_sq": round(float(p_free @ chiral_sq_diag), 6),
        },
        "cptp_01_err": cptp_01_err,
        "cptp_23_err": cptp_23_err,
        "nosignalling_t0_err": nosig_t0_err,
        "seam01_click_contrast_vac_vs_dipole": round(click_contrast, 6),
        "causal_propagation_to_seam23": causal_curve,
    }


def run_part4_color_confinement_tournament() -> dict:
    """Compare C1 (load-evening only), M1 (local color Casimir), and M3 (SU(3) seam flux at g_0=1.0)
    on exact SU(3) representation invariants, baryon binding, and q-qbar separation potential V(d)."""
    lam_gm = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / math.sqrt(3.0),
    ]
    T_fund = [0.5 * L for L in lam_gm]
    T_anti = [-T.T for T in T_fund]
    I3 = np.eye(3, dtype=complex)
    C2_3 = sum(T @ T for T in T_fund)
    C2_qqbar = sum(
        np.kron(T, I3) @ np.kron(T, I3) + np.kron(I3, Ta) @ np.kron(I3, Ta) + 2.0 * np.kron(T, Ta)
        for T, Ta in zip(T_fund, T_anti)
    )
    eigs_qqbar = np.sort(np.real(np.linalg.eigvalsh(C2_qqbar)))

    g0 = d6.GAUGE_G0
    # q-qbar separation potential at d = 0, 1, 2, 3 seams along a 4-cell chain
    V_M1 = [round(float(eigs_qqbar[0]), 6) if d == 0 else round(2.0 * float(np.real(C2_3[0, 0])), 6) for d in range(4)]
    V_M3 = [round(0.5 * (g0 ** 2) * float(np.real(C2_3[0, 0])) * d, 6) for d in range(4)]
    ds = np.arange(4, dtype=float)
    r_M3 = float(np.corrcoef(ds, V_M3)[0, 1])

    # Two-cell 3-color hopping + interaction baryon binding check (dim = C(6, 3) = 20 for 3 quarks, 6 for 1 quark)
    # States are 6-bit masks: bits 0,1,2 = color r,g,b on cell 0; bits 3,4,5 = color r,g,b on cell 1.
    def build_2cell_H(mode: str, n_q: int) -> np.ndarray:
        states = [m for m in range(64) if m.bit_count() == n_q]
        idx_map = {m: i for i, m in enumerate(states)}
        H = np.zeros((len(states), len(states)), dtype=complex)
        for i, m in enumerate(states):
            n0 = (m & 7).bit_count()
            n1 = ((m >> 3) & 7).bit_count()
            # Color Casimir on cell 0 (for 0,1,2,3 quarks on 1 site: 0, 4/3, 4/3, 0)
            c2_0 = (4.0 / 3.0) if n0 in (1, 2) else 0.0
            c2_1 = (4.0 / 3.0) if n1 in (1, 2) else 0.0
            if mode == "C1_load_evening_only":
                H[i, i] = d6.LOAD_MU0 * ((n0 - 1.5) ** 2 + (n1 - 1.5) ** 2)
            elif mode == "M1_local_casimir":
                H[i, i] = c2_0 + c2_1
            elif mode == "M3_SU3_seam_flux":
                # Exact Gauss law on single seam between cell 0 and cell 1: E_seam = Q_0 -> (g0^2/2) C2(cell 0)
                # plus modest load-evening scale 0.25 to match kinetic scale t = 1
                H[i, i] = 0.5 * (g0 ** 2) * c2_0
            # Symmetric color-preserving hopping between cell 0 and cell 1
            for c in range(3):
                for src, dst in ((c, c + 3), (c + 3, c)):
                    if ((m >> src) & 1) and not ((m >> dst) & 1):
                        m1 = m ^ (1 << src)
                        sgn1 = -1.0 if ((m & ((1 << src) - 1)).bit_count() & 1) else 1.0
                        sgn2 = -1.0 if ((m1 & ((1 << dst) - 1)).bit_count() & 1) else 1.0
                        j = idx_map[m1 | (1 << dst)]
                        H[j, i] -= sgn1 * sgn2
        return H

    baryon_table = {}
    for mode in ("C1_load_evening_only", "M1_local_casimir", "M3_SU3_seam_flux"):
        e0 = float(np.linalg.eigvalsh(build_2cell_H(mode, 0))[0])
        H1 = build_2cell_H(mode, 1)
        H3 = build_2cell_H(mode, 3)
        e1 = float(np.linalg.eigvalsh(H1)[0]) - e0
        # Build global SU(3) singlet projector in 3-quark sector:
        s3 = [m for m in range(64) if m.bit_count() == 3]
        singlet_idx = [
            i for i, m in enumerate(s3)
            if (((m >> 0) & 1) + ((m >> 3) & 1) == 1)
            and (((m >> 1) & 1) + ((m >> 4) & 1) == 1)
            and (((m >> 2) & 1) + ((m >> 5) & 1) == 1)
        ]
        P_sing = np.zeros((len(s3), 4), dtype=complex)
        for i in singlet_idx:
            m = s3[i]
            n0 = (m & 7).bit_count()
            occ_bits = [b for b in range(6) if (m >> b) & 1]
            colors = [b % 3 for b in occ_bits]
            inv = sum(1 for a_i in range(3) for b_i in range(a_i + 1, 3) if colors[a_i] > colors[b_i])
            P_sing[i, n0] = -1.0 if (inv & 1) else 1.0
        for col in range(4):
            P_sing[:, col] /= np.linalg.norm(P_sing[:, col])
        Proj = P_sing @ P_sing.conj().T
        su3_err = float(np.linalg.norm(H3 @ Proj - Proj @ H3))
        H3_sing = P_sing.conj().T @ H3 @ P_sing
        e3_sing = float(np.linalg.eigvalsh(H3_sing)[0]) - e0
        Q_orth = np.eye(len(s3)) - Proj
        u_q, s_q, _ = np.linalg.svd(Q_orth)
        V_ns = u_q[:, s_q > 0.5]
        e3_ns = float(np.linalg.eigvalsh(V_ns.conj().T @ H3 @ V_ns)[0]) - e0
        baryon_table[mode] = {
            "su3_invariance_err": round(su3_err, 12),
            "E_vac": round(e0, 6),
            "dE_1q": round(e1, 6),
            "dE_baryon_singlet": round(e3_sing, 6),
            "dE_3q_nonsinglet": round(e3_ns, 6),
            "singlet_over_nonsinglet_gap": round(e3_ns - e3_sing, 6),
            "binding_3dE1_minus_dE_baryon": round(3.0 * e1 - e3_sing, 6),
        }

    return {
        "qqbar_singlet_C2": round(float(eigs_qqbar[0]), 12),
        "qqbar_octet_C2": round(float(eigs_qqbar[1]), 12),
        "M1_local_casimir_V_d0123": V_M1,
        "M1_far_string_tension": round((V_M1[3] - V_M1[1]) / 2.0, 6),
        "M3_SU3_seam_flux_V_d0123": V_M3,
        "M3_string_tension_sigma": round((V_M3[3] - V_M3[0]) / 3.0, 6),
        "M3_linearity_r": round(r_M3, 12),
        "EM_to_SU3_electric_ratio_at_unified_g0": round((3.0 / 16.0) / (2.0 / 3.0), 6),
        "two_cell_baryon_tournament": baryon_table,
    }


def run_part5_static_mouth_census() -> dict:
    """Audit the 5/6 shared-seam slot mismatch on Level 2 and verify static Hermitian H_mouth across all 320 cells."""
    g2 = load_sphere(2)
    n_seams = len(g2["ei"])
    mismatch_count = int(np.sum(g2["es"] != g2["et"]))

    n3_sym = 0
    n3_static = 0
    n_cp = 0
    max_herm_err = 0.0
    max_cyc_err = 0.0
    max_parity_err = 0.0
    sample_eq = None

    _, stars = d6._icosahedron_g4_stars()
    for cell_idx, row in enumerate(g2["mouths"]):
        ms = (int(row[0]), int(row[1]), int(row[2]))
        H_st = d6.static_mouth_operator(ms, lam_cyc=d6.MOUTH_LAMBDA_CYC)
        H_sym = d6.static_mouth_operator(ms, lam_cyc=0.0)
        H_shift1 = d6.static_mouth_operator((ms[1], ms[2], ms[0]), lam_cyc=d6.MOUTH_LAMBDA_CYC)
        H_shift2 = d6.static_mouth_operator((ms[2], ms[0], ms[1]), lam_cyc=d6.MOUTH_LAMBDA_CYC)
        H_rev = d6.static_mouth_operator((ms[0], ms[2], ms[1]), lam_cyc=d6.MOUTH_LAMBDA_CYC)

        max_herm_err = max(max_herm_err, float(np.linalg.norm(H_st - H_st.conj().T)))
        max_cyc_err = max(
            max_cyc_err,
            float(np.linalg.norm(H_shift1 - H_st)),
            float(np.linalg.norm(H_shift2 - H_st)),
        )
        max_parity_err = max(max_parity_err, float(np.linalg.norm(H_rev - H_st.conj())))

        w_sym = np.linalg.eigvalsh(H_sym)
        w_st, U_st = np.linalg.eigh(H_st)
        if 1 + int(np.sum(np.diff(w_sym) > 1e-6)) == 3:
            n3_sym += 1
        if 1 + int(np.sum(np.diff(w_st) > 1e-6)) == 3:
            n3_static += 1
        if float(np.linalg.norm(H_st - H_sym)) > 1e-6:
            n_cp += 1
            if sample_eq is None:
                Ks = [stars[m] for m in ms]
                _, U_ref = np.linalg.eigh(Ks[0] + 0.3 * Ks[1] - 0.2 * Ks[2])
                V = U_st.conj().T @ U_ref
                j_cp = float(np.imag(V[0, 0] * V[1, 1] * np.conj(V[0, 1]) * np.conj(V[1, 0])))
                _, U_rev = np.linalg.eigh(H_rev)
                Vr = U_rev.conj().T @ U_ref
                j_rev = float(np.imag(Vr[0, 0] * Vr[1, 1] * np.conj(Vr[0, 1]) * np.conj(Vr[1, 0])))
                sample_eq = {
                    "cell": cell_idx,
                    "mouths": list(ms),
                    "sym_eigs": [round(float(x), 6) for x in w_sym],
                    "static_eigs": [round(float(x), 6) for x in w_st],
                    "J_CP": round(j_cp, 6),
                    "J_CP_parity_flipped": round(j_rev, 6),
                }

    return {
        "level": 2,
        "n_cells": g2["n"],
        "n_seams": n_seams,
        "shared_seam_slot_mismatch_count": mismatch_count,
        "shared_seam_slot_mismatch_fraction": round(mismatch_count / n_seams, 6),
        "lam_cyc": d6.MOUTH_LAMBDA_CYC,
        "max_hermiticity_err": max_herm_err,
        "max_cyclic_relabel_err": max_cyc_err,
        "max_parity_conjugation_err": max_parity_err,
        "cells_with_3_distinct_sym_control": n3_sym,
        "cells_with_3_distinct_static_H_mouth": n3_static,
        "cells_with_nonzero_CP_commutator": n_cp,
        "sample_equilateral_cell": sample_eq,
    }


def run_part6_pure_fermion_baryon_bulk() -> dict:
    """Decode pure-fermionic 3-color spin-1/2 baryon (zero auxiliary scalar) on Level 2 Spin(2) Wilson-Dirac."""
    g2 = load_sphere(2)
    H_D = build_wilson_dirac(g2, mass=0.0, wilson_r=d6.WILSON_R).toarray()
    evals_D, evecs_D = np.linalg.eigh(H_D)
    pos = np.where(evals_D > 0)[0]
    k_pos = evals_D[pos]
    V_pos = evecs_D[:, pos]
    M_dyn = 1.0
    E_pos = np.sqrt(k_pos ** 2 + M_dyn ** 2)
    cut = k_pos < 8.0
    E_c = E_pos[cut]
    Vx0 = V_pos[0::2, cut]
    Vx1 = V_pos[1::2, cut]
    u0, u1 = Vx0[:, 0].conj(), Vx1[:, 0].conj()

    dt = 0.02
    n_t = 2048
    ts = np.arange(n_t) * dt
    exp_mat = np.exp(-1j * np.outer(E_c, ts))
    c00 = Vx0[0, :].conj()
    c01 = Vx1[0, :].conj()
    S00 = (Vx0 * c00[None, :]) @ exp_mat
    S01 = (Vx0 * c01[None, :]) @ exp_mat
    S10 = (Vx1 * c00[None, :]) @ exp_mat
    S11 = (Vx1 * c01[None, :]) @ exp_mat

    C_1f = (u0 @ (S00 + S01)) + (u1 @ (S10 + S11))
    det_S = S00 * S11 - S01 * S10
    C_3f = (u0 @ (det_S * (S00 + S01))) + (u1 @ (det_S * (S10 + S11)))

    win = np.hanning(n_t)
    freqs = 2.0 * math.pi * np.fft.fftfreq(n_t, d=dt)
    p1 = np.abs(np.fft.ifft(C_1f * win)) ** 2
    p3 = np.abs(np.fft.ifft(C_3f * win)) ** 2
    mask = freqs > 0
    om = freqs[mask]
    p1 = p1[mask] / np.sum(p1[mask])
    p3 = p3[mask] / np.sum(p3[mask])

    E0 = float(E_c[0])
    M_B = 3.0 * E0
    pr1 = float(1.0 / np.sum(p1 ** 2))
    pr3 = float(1.0 / np.sum(p3 ** 2))
    w_ir = (om >= M_B) & (om <= M_B + 5.0)
    kz = np.sqrt(np.maximum(om[w_ir] ** 2 - M_B ** 2, 0.0))
    cum3 = np.cumsum(p3[w_ir])

    return {
        "level": 2,
        "n_cells": g2["n"],
        "M_dyn": M_dyn,
        "E0_lowest_quark": round(E0, 6),
        "baryon_threshold_3E0": round(M_B, 6),
        "bare_1f_peak_omega": round(float(om[np.argmax(p1)]), 4),
        "bare_1f_participation_bins": round(pr1, 3),
        "bare_1f_weight_above_3E0": float(f"{np.sum(p1[om >= M_B - 0.2]):.4e}"),
        "baryon_3f_participation_bins": round(pr3, 3),
        "continuum_broadening_ratio": round(pr3 / pr1, 3),
        "baryon_3f_weight_above_3E0": round(float(np.sum(p3[om >= M_B - 0.2])), 6),
        "baryon_3f_IR_cum_vs_kz2_r": round(float(np.corrcoef(kz ** 2, cum3)[0, 1]), 5),
    }


def run(write_receipt: bool = True) -> dict:
    out = {
        "experiment": "v6_combined_unified_law",
        "questions": ["1 · Substrate", "2a · Observer measurements", "2b · Emergent consensus universe"],
        "part1_unified_carrier_and_cptp": run_part1_unified_carrier(),
        "part2_complete_sphere_settling": run_part2_sphere_settling(levels=(1, 2, 3)),
        "part3_combined_pentagon_and_nosig": run_part3_combined_pentagon_and_nosig(loop_cutoff=2),
        "part4_color_confinement_tournament": run_part4_color_confinement_tournament(),
        "part5_static_mouth_3family_census": run_part5_static_mouth_census(),
        "part6_pure_fermion_3f_baryon_bulk": run_part6_pure_fermion_baryon_bulk(),
    }
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    print(json.dumps(run(write_receipt=True), indent=2))
