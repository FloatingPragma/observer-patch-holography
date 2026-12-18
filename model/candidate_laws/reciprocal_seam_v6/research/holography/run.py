"""Experiment 2: Per-observer 3+1D normal-translation decoding on deposited Level 2-3 echosahedral spheres."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import legval
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam_v6.geometry import (
    build_scalar_laplacian,
    build_wilson_dirac,
    load_sphere,
)

HERE = Path(__file__).resolve().parent


def group_scalar_shells(evals: np.ndarray, max_l: int = 6):
    shells = []
    idx = 0
    for ell in range(max_l + 1):
        mult = 2 * ell + 1
        sl = np.arange(idx, idx + mult)
        shells.append((ell, float(np.mean(evals[sl])), sl))
        idx += mult
    return shells


def run_test_2a(g: dict, L_sc_vals: np.ndarray, L_sc_vecs: np.ndarray, mass: float = 0.0, max_l: int = 6):
    area = g["cell_area"]
    H = build_wilson_dirac(g, mass=mass, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
    evals, evecs = eigh(H.toarray())
    pos = evals > 0.0
    neg = evals < 0.0
    E_pos, E_neg = evals[pos], evals[neg]
    U, V = evecs[:, pos], evecs[:, neg]
    dE = E_pos[:, None] - E_neg[None, :]

    shells = group_scalar_shells(L_sc_vals, max_l=max_l)
    inv_sqrt_A = 1.0 / np.sqrt(area)
    out = {}
    for ell, lam, sl in shells:
        k_ell = math.sqrt(max(lam, 0.0))
        W_sq = np.zeros_like(dE)
        for col in sl:
            Y2 = np.repeat(L_sc_vecs[:, col] * inv_sqrt_A, 2)
            M = U.conj().T @ (Y2[:, None] * V)
            W_sq += M.real * M.real + M.imag * M.imag
        W_sq /= len(sl)

        total_w = float(np.sum(W_sq))
        chi_static = float(2.0 * np.sum(W_sq / dE))
        sig = W_sq > 1e-8
        omega_min = float(np.min(dE[sig])) if np.any(sig) else float("nan")
        q_grid = []
        if ell >= 1:
            for q_ratio in (0.5, 1.0, 1.5, 2.0, 3.0):
                q_val = q_ratio * k_ell
                Om = math.sqrt(k_ell * k_ell + q_val * q_val)
                c_meas = float(np.sum(W_sq[dE <= Om]))
                c_pred = (k_ell * k_ell / (16.0 * math.pi)) * math.acosh(Om / k_ell)
                q_grid.append(
                    dict(
                        q=round(q_val, 4),
                        Omega=round(Om, 4),
                        C_meas=round(c_meas, 6),
                        C_maxwell_pred=round(c_pred, 6),
                        ratio=round(c_meas / c_pred, 4) if c_pred > 0 else None,
                    )
                )
        out[str(ell)] = dict(
            ell=ell,
            k_ell=round(k_ell, 5),
            total_weight=total_w,
            omega_min=round(omega_min, 5) if not math.isnan(omega_min) else None,
            chi_static=round(chi_static, 6),
            chi_over_k=round(chi_static / k_ell, 6) if k_ell > 1e-9 else None,
            continuum_chi_over_k=0.0625,
            cumulative_vs_maxwell=q_grid,
        )

    thetas = np.linspace(0.35, 2.6, 12)
    c_meas = np.zeros(max_l + 1)
    c_coul = np.zeros(max_l + 1)
    c_log2d = np.zeros(max_l + 1)
    for ell in range(1, max_l + 1):
        c_meas[ell] = (2 * ell + 1) / (4.0 * math.pi * out[str(ell)]["chi_static"])
        c_coul[ell] = 1.0
        c_log2d[ell] = (2 * ell + 1) / (4.0 * math.pi * ell * (ell + 1))

    v_meas = legval(np.cos(thetas), c_meas)
    v_coul = legval(np.cos(thetas), c_coul)
    v_log2d = legval(np.cos(thetas), c_log2d)
    corr_3d_coulomb = float(np.corrcoef(v_meas, v_coul)[0, 1])
    corr_2d_log = float(np.corrcoef(v_meas, v_log2d)[0, 1])
    ks = np.array([out[str(ell)]["k_ell"] for ell in range(1, max_l + 1)])
    chis = np.array([out[str(ell)]["chi_static"] for ell in range(1, max_l + 1)])
    chi_slope = float(np.polyfit(np.log(ks), np.log(chis), 1)[0])

    return dict(
        mass=mass,
        ward_l0_leakage=out["0"]["total_weight"],
        chi_power_slope=round(chi_slope, 4),
        corr_3d_coulomb=round(corr_3d_coulomb, 6),
        corr_2d_log=round(corr_2d_log, 6),
        shells=out,
    )


def run_test_2b(g: dict, L_sc_vals: np.ndarray, L_sc_vecs: np.ndarray, mass_psi: float = 0.0):
    n = g["n"]
    area = g["cell_area"]
    inv_sqrt_A = 1.0 / np.sqrt(area)
    Om_phi = np.sqrt(np.maximum(L_sc_vals, 0.0) + 0.25)

    H0 = build_wilson_dirac(g, mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
    e0, v0 = eigh(H0.toarray())
    pos0 = np.flatnonzero(e0 > 0.0)
    j_shells = [("j=1/2", 1.0, pos0[0:2]), ("j=3/2", 2.0, pos0[2:6]), ("j=5/2", 3.0, pos0[6:12])]

    if mass_psi == 0.0:
        evals_m, evecs_m = e0, v0
    else:
        Hm = build_wilson_dirac(g, mass=mass_psi, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
        evals_m, evecs_m = eigh(Hm.toarray())

    pos_m = evals_m > 0.0
    E_psi = evals_m[pos_m]
    U_psi = evecs_m[:, pos_m]
    E_pair = Om_phi[:, None] + E_psi[None, :]
    inv_2Om = 1.0 / (2.0 * Om_phi)
    Phi_scaled = L_sc_vecs * inv_sqrt_A[:, None]

    results = {}
    for label, k_j, idxs in j_shells:
        W_comp = np.zeros_like(E_pair)
        W_bare = np.zeros(len(E_psi))
        for col in idxs:
            chi = v0[:, col]
            ov_bare = chi.conj() @ U_psi
            W_bare += ov_bare.real ** 2 + ov_bare.imag ** 2
            chi_u = (chi.conj()[:, None] * U_psi).reshape(n, 2, -1).sum(axis=1)
            M = Phi_scaled.T @ chi_u
            W_comp += inv_2Om[:, None] * (M.real ** 2 + M.imag ** 2)
        W_comp /= len(idxs)
        W_bare /= len(idxs)

        w_min_comp = float(np.min(E_pair[W_comp > 1e-8]))
        w_min_bare = float(np.min(E_psi[W_bare > 1e-4]))

        q_scan = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0]
        curve, kz_vals, ic_vals = [], [], []
        for qv in q_scan:
            Om_cut = math.sqrt(k_j * k_j + qv * qv)
            ic = float(np.sum(W_comp[E_pair <= Om_cut]))
            ib = float(np.sum(W_bare[E_psi <= Om_cut]))
            kz = math.sqrt(max(qv * qv - mass_psi * mass_psi, 0.0))
            curve.append(
                dict(
                    q=qv,
                    Omega=round(Om_cut, 4),
                    k_z_pred=round(kz, 4),
                    I_composite=round(ic, 5),
                    I_bare_control=round(ib, 5),
                )
            )
            if kz >= 1.0:
                kz_vals.append(kz)
                ic_vals.append(ic)

        r_kz = float(np.corrcoef(kz_vals, ic_vals)[0, 1]) if len(kz_vals) >= 3 else float("nan")
        slope_kz = float(np.polyfit(kz_vals, ic_vals, 1)[0]) if len(kz_vals) >= 3 else float("nan")
        results[label] = dict(
            k_j=k_j,
            mass_psi=mass_psi,
            omega_min_composite=round(w_min_comp, 5),
            omega_min_bare=round(w_min_bare, 5),
            expected_threshold_sqrt_kj2_M2=round(math.sqrt(k_j * k_j + mass_psi * mass_psi), 5),
            corr_I_vs_kz=round(r_kz, 6),
            slope_dI_dkz=round(slope_kz, 5),
            continuum_slope_1_over_16pi=round(1.0 / (16.0 * math.pi), 5),
            curve=curve,
        )
    return results


def run_test_2c(g: dict, L_sc_vals: np.ndarray, L_sc_vecs: np.ndarray):
    n = g["n"]
    area = g["cell_area"]
    H = build_wilson_dirac(g, mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
    evals, evecs = eigh(H.toarray())
    pos = evals > 0.0
    E_pos = evals[pos]
    U_pos = evecs[:, pos]
    Om_phi = np.sqrt(np.maximum(L_sc_vals, 0.0) + 0.25)

    x1 = 0
    x2, x3 = int(g["nb"][0, 0]), int(g["nb"][0, 1])
    f0 = np.zeros(2 * n, dtype=complex)
    f0[2 * x1] = 1.0
    c_f = U_pos.conj().T @ f0
    c_f /= np.linalg.norm(c_f)

    s0 = np.zeros(n, dtype=float)
    s0[x1] = 1.0
    c_s = L_sc_vecs.T @ s0
    c_s /= np.linalg.norm(c_s)

    scan = []
    for L_g in (0.0, 0.005, 0.02, 0.1, 0.5, 2.0, 10.0, 50.0):
        f_L = (U_pos @ (np.exp(-1j * L_g * (E_pos ** 3)) * c_f)).reshape(n, 2)
        s_L = L_sc_vecs @ (np.exp(-1j * L_g * (Om_phi ** 3)) * c_s)
        pf = np.sum(np.abs(f_L) ** 2, axis=1)
        ps = np.abs(s_L) ** 2
        v2_local = float(np.sum(ps * pf / area))
        v3_conn = float(np.sum(ps * (pf ** 2) / (area ** 2)))
        g_dimless = float(v3_conn / (v2_local * (1.0 / (4.0 * math.pi))))
        scan.append(
            dict(
                L_gauss=L_g,
                norm_f=round(float(np.sum(pf)), 8),
                norm_s=round(float(np.sum(ps)), 8),
                peak_cell0_density=round(float(pf[x1]), 6),
                V2_overlap=round(v2_local, 5),
                V3_connected=round(v3_conn, 5),
                g_3pt_ratio_to_uniform=round(g_dimless, 4),
            )
        )
    return dict(patch_cells=[x1, x2, x3], gaussianizer_scan=scan)


def run(levels=(2, 3), write_receipt: bool = True):
    summary = {}
    for L in levels:
        g = load_sphere(L)
        L_sc = build_scalar_laplacian(g, enrolled_only=False)
        L_sc_vals, L_sc_vecs = eigh(L_sc.toarray())
        summary[str(L)] = dict(
            test_2a_massless=run_test_2a(g, L_sc_vals, L_sc_vecs, mass=0.0, max_l=6),
            test_2a_massive_control=run_test_2a(g, L_sc_vals, L_sc_vecs, mass=2.0, max_l=6),
            test_2b_massless=run_test_2b(g, L_sc_vals, L_sc_vecs, mass_psi=0.0),
            test_2b_massive=run_test_2b(g, L_sc_vals, L_sc_vecs, mass_psi=2.0),
            test_2c_gaussianizer=run_test_2c(g, L_sc_vals, L_sc_vecs),
        )
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    res = run()
    for L in ("2", "3"):
        r2a = res[L]["test_2a_massless"]
        r2b = res[L]["test_2b_massive"]["j=3/2"]
        print(f"Level {L}: Ward={r2a['ward_l0_leakage']:.2e}, corr_3D_Coulomb={r2a['corr_3d_coulomb']}, corr_kz={r2b['corr_I_vs_kz']}")
