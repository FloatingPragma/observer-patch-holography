"""Experiment 3: Dynamical mass generation from load-evening penalty and EW Meissner splitting on C^3 (+) C^2."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq

from model.candidate_laws.reciprocal_seam_v6.geometry import build_wilson_dirac, load_sphere

HERE = Path(__file__).resolve().parent


def run_test_3a_gap(levels=(1, 2, 3)):
    out = {}
    for L in levels:
        g = load_sphere(L)
        n = g["n"]
        a_mean = float(np.mean(g["arc"]))
        H0 = build_wilson_dirac(g, mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
        absE = np.abs(eigvalsh(H0.toarray()))
        lam_uv = float(np.max(absE))

        inv_gc = float(np.sum(1.0 / absE) / (4.0 * math.pi))
        g_c = 1.0 / inv_gc
        kappa_c = g_c / a_mean

        scan = []
        for eps in (-0.10, -0.02, 0.0, 0.005, 0.01, 0.02, 0.05, 0.10, 0.25, 0.50, 1.00):
            g_val = g_c * (1.0 + eps)
            if eps <= 0.0:
                M = 0.0
            else:
                target = 1.0 / g_val
                f = lambda m: float(np.sum(1.0 / np.sqrt(absE * absE + m * m)) / (4.0 * math.pi)) - target
                hi = 1.0
                while f(hi) > 0.0:
                    hi *= 2.0
                M = float(brentq(f, 0.0, hi, xtol=1e-12))
            scan.append(
                dict(
                    delta_over_muc=eps,
                    M_sphere=round(M, 6),
                    M_over_Lambda_UV=round(M / lam_uv, 6),
                    M_times_a=round(M * a_mean, 6),
                )
            )
        xs = np.array([r["delta_over_muc"] for r in scan if 0.0 < r["delta_over_muc"] <= 0.10])
        ys = np.array([r["M_over_Lambda_UV"] for r in scan if 0.0 < r["delta_over_muc"] <= 0.10])
        beta_fit = float(np.polyfit(np.log(xs), np.log(ys), 1)[0])
        out[str(L)] = dict(
            cells=n,
            a_mean=round(a_mean, 6),
            Lambda_UV=round(lam_uv, 4),
            g_c_sphere=round(g_c, 6),
            kappa_c_lattice=round(kappa_c, 6),
            critical_exponent_beta=round(beta_fit, 4),
            gap_scan=scan,
        )
    return out


def run_test_3b_ew_meissner(level: int = 2):
    g = load_sphere(level)
    H0 = build_wilson_dirac(g, mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
    evals0 = eigvalsh(H0.toarray())

    Q_5 = np.diag([-1.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0, 1.0, 0.0])
    T3_L = np.diag([0.0, 0.0, 0.0, 0.5, -0.5])
    T1_L = np.zeros((5, 5), dtype=complex)
    T1_L[3, 4] = T1_L[4, 3] = 0.5
    T2_L = np.zeros((5, 5), dtype=complex)
    T2_L[3, 4], T2_L[4, 3] = -0.5j, +0.5j
    C1_5 = np.zeros((5, 5), dtype=complex)
    C1_5[0, 1] = C1_5[1, 0] = 0.5

    sin2_tw = float(np.trace(T3_L @ T3_L).real / np.trace(Q_5 @ Q_5).real)
    cos2_tw = 1.0 - sin2_tw
    Z_L = (T3_L - sin2_tw * Q_5) / math.sqrt(cos2_tw)
    Z_R = (-sin2_tw * Q_5) / math.sqrt(cos2_tw)
    A_L = math.sqrt(sin2_tw) * Q_5
    A_R = math.sqrt(sin2_tw) * Q_5

    generators = {
        "photon_A": (A_L, A_R),
        "gluon_C1": (C1_5, C1_5),
        "W1_boson": (T1_L, np.zeros((5, 5), dtype=complex)),
        "W2_boson": (T2_L, np.zeros((5, 5), dtype=complex)),
        "Z_boson": (Z_L, Z_R),
    }

    def compute_meissner(M_mat: np.ndarray):
        G_10 = {
            name: np.block([[GL, np.zeros((5, 5))], [np.zeros((5, 5)), GR]])
            for name, (GL, GR) in generators.items()
        }
        masses_sq = {name: 0.0 for name in generators}
        I5 = np.eye(5, dtype=complex)
        for E in evals0:
            h10 = np.block([[E * I5, M_mat], [M_mat.conj().T, -E * I5]])
            w, v = eigh(h10)
            p_idx, h_idx = w > 0.0, w < 0.0
            vp, vh = v[:, p_idx], v[:, h_idx]
            dE = w[p_idx][:, None] - w[h_idx][None, :]
            for name, G in G_10.items():
                mat = vp.conj().T @ G @ vh
                masses_sq[name] += float(np.sum((mat.real ** 2 + mat.imag ** 2) / dE))
        for name in masses_sq:
            masses_sq[name] *= 2.0 / (4.0 * math.pi)
        return masses_sq

    res_sym = compute_meissner(np.zeros((5, 5), dtype=complex))
    res_ew_custodial = compute_meissner(np.diag([0.5, 0.5, 0.5, 0.5, 0.5]).astype(complex))
    res_ew_split = compute_meissner(np.diag([0.5, 0.5, 0.5, 0.5, 0.0]).astype(complex))
    mw2_mz2 = res_ew_custodial["W1_boson"] / res_ew_custodial["Z_boson"]
    rho = mw2_mz2 / cos2_tw

    return dict(
        level=level,
        sin2_theta_W=sin2_tw,
        cos2_theta_W=cos2_tw,
        symmetric_M0=res_sym,
        broken_custodial_M05=res_ew_custodial,
        mw2_over_mz2_custodial=round(mw2_mz2, 6),
        rho_parameter_custodial=round(rho, 6),
        broken_split_mnu0=res_ew_split,
    )


def run(levels=(1, 2, 3), meissner_level: int = 2, write_receipt: bool = True):
    out = dict(test_3a_gap=run_test_3a_gap(levels=levels), test_3b_ew_meissner=run_test_3b_ew_meissner(level=meissner_level))
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    r = run()
    print("3A kappa_c:", {k: v["kappa_c_lattice"] for k, v in r["test_3a_gap"].items()})
    print("3B M_W^2/M_Z^2:", r["test_3b_ew_meissner"]["mw2_over_mz2_custodial"], "rho:", r["test_3b_ew_meissner"]["rho_parameter_custodial"])
