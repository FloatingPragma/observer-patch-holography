"""Experiment 4: Oriented cyclic 3-gateway (0 -> 1 -> 2) Floquet splitting of 3 families and CP violation."""
from __future__ import annotations

import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm, logm

from model.candidate_laws.reciprocal_seam_v5 import charts, spheres
from model.executable_model import carrier

HERE = Path(__file__).resolve().parent


def icosahedron_laplacian():
    A = np.zeros((12, 12), dtype=float)
    for u, v in carrier.CELL_SEAMS:
        A[u, v] = 1.0
        A[v, u] = 1.0
    deg = A.sum(axis=1)
    assert np.allclose(deg, 5.0)
    L = np.diag(deg) - A
    w, v = eigh(L)
    tilt_mask = np.abs(w - (5.0 - math.sqrt(5.0))) < 1e-6
    assert int(tilt_mask.sum()) == 3
    return A, L, v[:, tilt_mask]


def star_laplacian(A: np.ndarray, port: int):
    K = np.zeros((12, 12), dtype=float)
    for q in np.flatnonzero(A[port] > 0.5):
        K[port, port] += 1.0
        K[q, q] += 1.0
        K[port, q] -= 1.0
        K[q, port] -= 1.0
    return K


def floquet_heff(U: np.ndarray, tau: float):
    assert float(np.max(np.abs(U.conj().T @ U - np.eye(len(U))))) < 1e-11
    H_eff = (1j / tau) * logm(U)
    return 0.5 * (H_eff + H_eff.conj().T)


def jarlskog(Vu: np.ndarray, Vd: np.ndarray):
    V = Vu.conj().T @ Vd
    J = float(np.imag(V[0, 0] * V[1, 1] * np.conj(V[0, 1]) * np.conj(V[1, 0])))
    return V, J


def inspect_mouths(level: int):
    board = spheres.preparation(level)
    mouths = board["mouths"].astype(int)
    A, _, _ = icosahedron_laplacian()
    A2 = (A @ A > 0).astype(int)
    dist = np.full((12, 12), 3, dtype=int)
    np.fill_diagonal(dist, 0)
    dist[A > 0] = 1
    dist[(dist == 3) & (A2 > 0)] = 2
    counts = Counter(
        tuple(sorted([int(dist[m0, m1]), int(dist[m1, m2]), int(dist[m2, m0])]))
        for m0, m1, m2 in mouths
    )
    return mouths, {str(k): int(v) for k, v in sorted(counts.items())}


def run_3x3_comparison(H_list: list[np.ndarray], label: str, tau_scan=(0.1, 0.3, 0.6, 1.0, 1.4)):
    H0, H1, H2 = H_list
    H_sym = H0 + H1 + H2
    w_sym, _ = eigh(H_sym)
    imag_sym = float(np.max(np.abs(H_sym.imag)))
    c01 = float(np.linalg.norm(H0 @ H1 - H1 @ H0))
    c12 = float(np.linalg.norm(H1 @ H2 - H2 @ H1))
    c20 = float(np.linalg.norm(H2 @ H0 - H0 @ H2))
    D_ref = np.diag([0.0, 0.15, -0.15])

    rows = []
    for tau in tau_scan:
        U_cyc = expm(-1j * tau * H2) @ expm(-1j * tau * H1) @ expm(-1j * tau * H0)
        H_cyc = floquet_heff(U_cyc, tau)
        w_cyc, _ = eigh(H_cyc)
        imag_cyc = float(np.max(np.abs(H_cyc.imag)))

        U_pal = (
            expm(-0.5j * tau * H0)
            @ expm(-0.5j * tau * H1)
            @ expm(-1.0j * tau * H2)
            @ expm(-0.5j * tau * H1)
            @ expm(-0.5j * tau * H0)
        )
        H_pal = floquet_heff(U_pal, tau)
        w_pal, _ = eigh(H_pal)
        imag_pal = float(np.max(np.abs(H_pal.imag)))

        _, v_cyc_u = eigh(H_cyc + D_ref)
        H_cyc_d = floquet_heff(expm(-1.5j * tau * H2) @ expm(-1.5j * tau * H1) @ expm(-1.5j * tau * H0), 1.5 * tau)
        _, v_cyc_d = eigh(H_cyc_d - D_ref)
        _, J_cyc = jarlskog(v_cyc_u, v_cyc_d)

        _, v_pal_u = eigh(H_pal + D_ref)
        H_pal_d = floquet_heff(
            expm(-0.75j * tau * H0)
            @ expm(-0.75j * tau * H1)
            @ expm(-1.5j * tau * H2)
            @ expm(-0.75j * tau * H1)
            @ expm(-0.75j * tau * H0),
            1.5 * tau,
        )
        _, v_pal_d = eigh(H_pal_d - D_ref)
        _, J_pal = jarlskog(v_pal_u, v_pal_d)

        _, v_sym_u = eigh(H_sym + D_ref)
        _, v_sym_d = eigh(1.5 * H_sym - D_ref)
        _, J_sym = jarlskog(v_sym_u, v_sym_d)

        gaps_cyc = [float(w_cyc[1] - w_cyc[0]), float(w_cyc[2] - w_cyc[1])]
        rows.append(
            dict(
                tau=tau,
                eigs_cyc=[round(float(x), 6) for x in w_cyc],
                gaps_cyc=[round(x, 6) for x in gaps_cyc],
                min_gap_cyc=round(min(gaps_cyc), 6),
                imag_norm_cyc=round(imag_cyc, 6),
                J_cyc=round(J_cyc, 6),
                eigs_pal=[round(float(x), 6) for x in w_pal],
                imag_norm_pal=round(imag_pal, 12),
                J_pal=round(J_pal, 12),
                J_sym=round(J_sym, 12),
            )
        )

    gaps_sym = [float(w_sym[1] - w_sym[0]), float(w_sym[2] - w_sym[1])]
    return dict(
        label=label,
        commutator_norms=[round(c01, 5), round(c12, 5), round(c20, 5)],
        symmetric_control=dict(
            eigs=[round(float(x), 6) for x in w_sym],
            gaps=[round(x, 6) for x in gaps_sym],
            distinct_count=int(1 + sum(g > 1e-6 for g in gaps_sym)),
            imag_norm=round(imag_sym, 12),
        ),
        tau_scan=rows,
    )


def run(write_receipt: bool = True):
    A, L_ico, B_tilt = icosahedron_laplacian()
    mouths_L2, counts_L2 = inspect_mouths(2)
    _, counts_L3 = inspect_mouths(3)
    m0, m1, m2 = map(int, mouths_L2[0])

    K_12 = [star_laplacian(A, m) for m in (m0, m1, m2)]
    K_tilt = [B_tilt.T @ K @ B_tilt for K in K_12]
    res_tilt = run_3x3_comparison(K_tilt, "12-port G/4 tilt band (3x3 star Laplacians of cell-0 mouths)")

    H_booked = charts.booked_generators()
    H_color = [H_booked[m][:3, :3].copy() for m in (m0, m1, m2)]
    res_color = run_3x3_comparison(H_color, "Native 5-level booked_generators() 3x3 block on cell-0 mouths")

    H12_sym = 0.2 * L_ico + K_12[0] + K_12[1] + K_12[2]
    w12_sym, v12_sym = eigh(H12_sym)
    ov_sym = np.sum(np.abs(B_tilt.T @ v12_sym) ** 2, axis=0)
    idx_sym = np.sort(np.argsort(ov_sym)[-3:])
    e_tilt_sym = np.sort(w12_sym[idx_sym])

    full12_rows = []
    for tau in (0.1, 0.3, 0.6):
        U12 = (
            expm(-1j * tau * (0.2 / 3 * L_ico + K_12[2]))
            @ expm(-1j * tau * (0.2 / 3 * L_ico + K_12[1]))
            @ expm(-1j * tau * (0.2 / 3 * L_ico + K_12[0]))
        )
        H12 = floquet_heff(U12, tau)
        w12, v12 = eigh(H12)
        ov = np.sum(np.abs(B_tilt.T @ v12) ** 2, axis=0)
        idx = np.sort(np.argsort(ov)[-3:])
        e_tilt = np.sort(w12[idx])
        gaps = [float(e_tilt[1] - e_tilt[0]), float(e_tilt[2] - e_tilt[1])]
        full12_rows.append(
            dict(
                tau=tau,
                tilt_eigs=[round(float(x), 6) for x in e_tilt],
                tilt_overlaps=[round(float(ov[i]), 4) for i in idx],
                min_gap=round(min(gaps), 6),
                imag_norm_12x12=round(float(np.max(np.abs(H12.imag))), 6),
            )
        )

    out = dict(
        mouth_distance_counts_L2=counts_L2,
        mouth_distance_counts_L3=counts_L3,
        sample_mouths=[m0, m1, m2],
        tilt_band_3x3=res_tilt,
        booked_generators_3x3=res_color,
        full_12x12_control_tilt_eigs=[round(float(x), 6) for x in e_tilt_sym],
        full_12x12_cyc=full12_rows,
    )
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    r = run()
    print("Control 12x12 eigs:", r["full_12x12_control_tilt_eigs"])
    print("Oriented tau=0.6 eigs:", r["full_12x12_cyc"][-1]["tilt_eigs"])
