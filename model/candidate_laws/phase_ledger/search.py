"""Systematic head-to-head search across local repair-law families on Level 2 (N = 320).

Compares four local seam-update families strictly on coordinate-free complete echosahedral spheres
(no Voronoi circumcenter embedding, no Phase-2 Hamiltonian):
  1. Classical recorded-tie control (`A0_classical_recorded_ties`)
  2. Unmodified 12-port cell coherent seam-phase QCAs (`A1_single_pass_pi8`,
     `U0_canonical_cyclic_pi24`, and fluxed variants `U1`..`U6`)
  3. Zero-coordinate combinatorial Spin(2) local 2-cell seam QCAs (`+C^2_spin`:
     `A5_D1_noYam_r1`, `A6_D1b_Yam_r1`, and doubler control `A7_D1b_r0_ctrl`)
  4. Local 2-cell dissipative bond-phase cooling from T = infinity (`B0` vs `B1` on N = 6)

Writes reproducible results to `search_receipt.json`.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm, schur

from model.candidate_laws.reciprocal_seam_v5 import spheres

from . import law, pipeline
from .spin_geometry import load_intrinsic_sphere

HERE = Path(__file__).resolve().parent


def _phases_for_face_flux(C: np.ndarray, target_flux: np.ndarray) -> np.ndarray:
    rhs = target_flux.copy()
    q_tot = round(float(np.sum(rhs)) / (2.0 * math.pi))
    rhs[0] -= 2.0 * math.pi * q_tot
    psi = np.linalg.lstsq(C.T @ C, rhs, rcond=None)[0]
    return C @ psi


def _build_spin2_seam_qca(
    g: dict,
    ei: np.ndarray,
    ej: np.ndarray,
    layers: list[list[int]],
    wilson_r: float = 1.0,
    dt_round: float = 0.4,
    n_cycles: int = 1,
    u1_angles: np.ndarray | None = None,
) -> tuple[np.ndarray, float]:
    """Strictly 2-cell 4x4 local unitary seam QCA for zero-coordinate combinatorial Spin(2) Dirac."""
    n = g["n"]
    g_edge = {(int(g["ei"][k]), int(g["ej"][k])): k for k in range(len(g["ei"]))}
    perm_idx = np.array([g_edge[(int(ei[s]), int(ej[s]))] for s in range(len(ei))], dtype=np.int64)

    th_ij = g["th_ij"][perm_idx]
    th_ji = g["th_ji"][perm_idx]
    om = g["omega_ij"][perm_idx]
    dual_len = g["dual_len"][perm_idx]
    arc = g["arc"][perm_idx]
    area = g["cell_area"]
    u1 = np.ones(len(ei), dtype=complex) if u1_angles is None else np.exp(1j * u1_angles)

    a_mean = float(np.mean(g["arc"]))
    w_dirac = a_mean * dual_len / (2.0 * np.sqrt(area[ei] * area[ej]))
    w_wilson = 0.5 * wilson_r * (a_mean ** 2) * (dual_len / arc)

    k01_ij = -1j * w_dirac * np.exp(-1j * th_ij) * om.conj() * u1
    k10_ij = -1j * w_dirac * np.exp(+1j * th_ij) * om * u1
    k01_ji = -1j * w_dirac * np.exp(-1j * th_ji) * om * u1.conj()
    k10_ji = -1j * w_dirac * np.exp(+1j * th_ji) * om.conj() * u1.conj()
    b01 = 0.5 * (k01_ij + k10_ji.conj())
    b10 = 0.5 * (k10_ij + k01_ji.conj())
    ww_off = w_wilson / np.sqrt(area[ei] * area[ej])
    w00 = -ww_off * om * u1
    w11 = +ww_off * om.conj() * u1
    du = w_wilson / area[ei]
    dv = w_wilson / area[ej]

    dt_sub = dt_round / (6.0 * n_cycles)
    gates = np.zeros((len(ei), 4, 4), dtype=complex)
    for s in range(len(ei)):
        hs = np.array(
            [
                [du[s], 0.0, w00[s], b01[s]],
                [0.0, -du[s], b10[s], w11[s]],
                [w00[s].conj(), b10[s].conj(), dv[s], 0.0],
                [b01[s].conj(), w11[s].conj(), 0.0, -dv[s]],
            ],
            dtype=complex,
        )
        gates[s] = expm(-1j * dt_sub * hs)

    U = np.eye(2 * n, dtype=complex)
    perms = (
        (layers[0], layers[1], layers[2], layers[2], layers[1], layers[0]),
        (layers[1], layers[2], layers[0], layers[0], layers[2], layers[1]),
        (layers[2], layers[0], layers[1], layers[1], layers[0], layers[2]),
    )
    for _ in range(n_cycles):
        for seq in perms:
            for lay in seq:
                for s in lay:
                    u, v = int(ei[s]), int(ej[s])
                    idx4 = [2 * u, 2 * u + 1, 2 * v, 2 * v + 1]
                    U[idx4, :] = gates[s] @ U[idx4, :]
    return U, a_mean


def run_cooling_from_infinite_temperature(n_sites: int = 6, gamma: float = 0.25, n_rounds: int = 60) -> dict:
    """Compare pure unitary fair ties (B0) against local 2-cell bond-phase cooling (B1) from T = infinity."""
    states = [m for m in range(1 << n_sites) if m.bit_count() == n_sites // 2]
    idx = {m: i for i, m in enumerate(states)}
    dim = len(states)

    # Free-fermion ring Hamiltonian H_ring = -sum (c_i^dag c_{i+1} + h.c.)
    H = np.zeros((dim, dim), dtype=complex)
    edges = [(i, (i + 1) % n_sites) for i in range(n_sites)]
    for fi, m in enumerate(states):
        for u, v in edges:
            bu, bv = (m >> u) & 1, (m >> v) & 1
            if bu != bv:
                m2 = m ^ (1 << u) ^ (1 << v)
                lo, hi = (u, v) if u < v else (v, u)
                parity = ((m >> (lo + 1)) & ((1 << (hi - lo - 1)) - 1)).bit_count()
                sgn = -1.0 if (parity & 1) else 1.0
                H[idx[m2], fi] -= sgn
    evals, evecs = eigh(H)
    e_gs = float(evals[0])
    psi_gs = evecs[:, 0]

    # Build local 2-cell number-conserving CPTP bond channel on every seam (u, v):
    # K_cool = sqrt(gamma) |+><-|, K_stay = I + (sqrt(1 - gamma) - 1) |-><-| on the odd-tie subspace.
    def edge_kraus(u: int, v: int, g_cool: float) -> tuple[list[np.ndarray], float]:
        K0 = np.eye(dim, dtype=complex)
        K1 = np.zeros((dim, dim), dtype=complex)
        seen: set[int] = set()
        for fi, m in enumerate(states):
            if fi in seen:
                continue
            bu, bv = (m >> u) & 1, (m >> v) & 1
            if bu == bv:
                continue
            m2 = m ^ (1 << u) ^ (1 << v)
            fj = idx[m2]
            seen.add(fi)
            seen.add(fj)
            lo, hi = (u, v) if u < v else (v, u)
            parity = ((m >> (lo + 1)) & ((1 << (hi - lo - 1)) - 1)).bit_count()
            sgn = -1.0 if (parity & 1) else 1.0
            # Ground-bond state |+> = (|m> + sgn |m2>)/sqrt(2), antibonding |-> = (|m> - sgn |m2>)/sqrt(2)
            vp = np.zeros(dim, dtype=complex)
            vm = np.zeros(dim, dtype=complex)
            vp[fi], vp[fj] = 1.0 / math.sqrt(2.0), sgn / math.sqrt(2.0)
            vm[fi], vm[fj] = 1.0 / math.sqrt(2.0), -sgn / math.sqrt(2.0)
            K1 += math.sqrt(g_cool) * np.outer(vp, vm.conj())
            K0 += (math.sqrt(1.0 - g_cool) - 1.0) * np.outer(vm, vm.conj())
        # Compose with unitary fair-tie seam rotation exp(-i (pi/16) H_edge)
        H_e = np.zeros((dim, dim), dtype=complex)
        for fi, m in enumerate(states):
            if ((m >> u) & 1) != ((m >> v) & 1):
                m2 = m ^ (1 << u) ^ (1 << v)
                lo, hi = (u, v) if u < v else (v, u)
                parity = ((m >> (lo + 1)) & ((1 << (hi - lo - 1)) - 1)).bit_count()
                sgn = -1.0 if (parity & 1) else 1.0
                H_e[idx[m2], fi] -= sgn
        U_e = expm(-1j * (math.pi / 16.0) * H_e)
        ops = [U_e @ K0, U_e @ K1] if g_cool > 0.0 else [U_e]
        err = float(np.linalg.norm(sum(k.conj().T @ k for k in ops) - np.eye(dim)))
        return ops, err

    out = {}
    for label, g_val in (("B0_unitary_tie_only", 0.0), ("B1_local_bond_cooling", gamma)):
        edge_ops = []
        max_cptp = 0.0
        for u, v in edges:
            ops_e, err_e = edge_kraus(u, v, g_val)
            edge_ops.append(ops_e)
            max_cptp = max(max_cptp, err_e)
        rho = np.eye(dim, dtype=complex) / dim
        for _ in range(n_rounds):
            for ops_e in edge_ops:
                rho = sum(k @ rho @ k.conj().T for k in ops_e)
        ev_r = np.clip(np.linalg.eigvalsh(0.5 * (rho + rho.conj().T)), 1e-15, 1.0)
        s_over_max = float(-np.sum(ev_r * np.log(ev_r)) / math.log(dim))
        e_fin = float(np.real(np.trace(rho @ H)))
        fid_gs = float(np.real(psi_gs.conj() @ (rho @ psi_gs)))
        out[label] = {
            "n_sites": n_sites,
            "dim": dim,
            "gamma": g_val,
            "cptp_err": float(f"{max_cptp:.2e}"),
            "energy_fraction_of_gs": round(e_fin / e_gs, 4),
            "gs_fidelity_init": round(1.0 / dim, 4),
            "gs_fidelity_final": round(fid_gs, 4),
            "entropy_over_S_max": round(s_over_max, 4),
        }
    return out


def run(write_receipt: bool = True) -> dict:
    board = spheres.preparation(2)
    nb = board["neighbors"].astype(np.int64)
    back = board["reverse"].astype(np.int64)
    n = len(nb)
    ei, ej, layers = law.tait_three_matchings(nb, back)
    d0 = pipeline._bfs_dist(nb, 0)
    max_d = int(d0.max())
    anti = np.flatnonzero(d0 >= max_d - 1)
    equa = np.flatnonzero(d0 == max_d // 2)
    L_vals, L_vecs = eigh(pipeline._graph_laplacian(nb))
    ops = law.build_dual_corner_operators(nb, back)
    C, ring, A_face = ops["C"], ops["ring"], ops["A_face"]
    F = len(ring)
    ph1, _ = pipeline._graph_monopole_phases(C, A_face, 1)
    ph2, _ = pipeline._graph_monopole_phases(C, A_face, 2)
    dt = math.pi / 4.0

    # 1. Classical recorded-tie control
    p_sw_sub = math.sin(law.TIE_SUB_ANGLE) ** 2
    seq_cyc = [
        layers[0], layers[1], layers[2], layers[2], layers[1], layers[0],
        layers[1], layers[2], layers[0], layers[0], layers[2], layers[1],
        layers[2], layers[0], layers[1], layers[1], layers[0], layers[2],
    ]
    P_cl = np.zeros((30, n))
    cur_cl = np.zeros(n, dtype=float)
    cur_cl[0] = 1.0
    P_cl[0] = cur_cl
    for t in range(1, 30):
        nxt = cur_cl.copy()
        for lay in seq_cyc:
            u, v = ei[lay], ej[lay]
            pu, pv = nxt[u].copy(), nxt[v].copy()
            nxt[u] = (1.0 - p_sw_sub) * pu + p_sw_sub * pv
            nxt[v] = p_sw_sub * pu + (1.0 - p_sw_sub) * pv
        cur_cl = nxt
        P_cl[t] = cur_cl
    t_early_cl = np.arange(1, 9, dtype=float)
    rms_cl = 0.5 * float(np.polyfit(np.log(t_early_cl), np.log([float(np.dot(P_cl[int(t)], d0 ** 2)) for t in t_early_cl]), 1)[0])
    focus_cl = float(np.max(P_cl[:, anti].mean(axis=1)) / max(np.max(P_cl[:, equa].mean(axis=1)), 1e-15))
    classical_ctrl = {
        "rms_exponent": round(rms_cl, 4),
        "antipode_focus": round(focus_cl, 4),
        "offdiag_vacuum_correlation": 0.0,
    }

    # 2. Unmodified 12-port cell seam QCA sweep (A1, U0..U6)
    es = np.array([int(np.flatnonzero(nb[ei[s]] == ej[s])[0]) for s in range(len(ei))])
    et = np.array([int(back[ei[s], es[s]]) for s in range(len(ei))])
    unmod_specs = [
        ("A1_single_pass_pi8", None, law.TIE_HALF_ANGLE),
        ("U0_canonical_cyclic_pi24", np.zeros(len(ei)), None),
        ("U1_all_corners_pi", _phases_for_face_flux(C, np.full(F, math.pi)), None),
        ("U2_pentagons_pi", _phases_for_face_flux(C, np.where(ring == 5, math.pi, 0.0)), None),
        ("U3_pentagons_pi_over_2", _phases_for_face_flux(C, np.where(ring == 5, math.pi / 2.0, 0.0)), None),
        ("U4_pentagons_pi_over_3", _phases_for_face_flux(C, np.where(ring == 5, math.pi / 3.0, 0.0)), None),
        ("U5_slot_phase_2pi3", (2.0 * math.pi / 3.0) * (es - et), None),
        ("U6_hex_pi_pent_0", _phases_for_face_flux(C, np.where(ring == 6, math.pi, 0.0)), None),
    ]
    unmod_results = {}
    for name, ph, th_override in unmod_specs:
        U = law.build_seam_qca_unitary(n, ei, ej, layers, theta_half=th_override, u1_angles=ph, n_cycles=1)
        T, Z = schur(U, output="complex")
        w = -np.angle(np.diag(T)) / dt
        neg = np.flatnonzero(w < -1e-9)
        pos = np.flatnonzero(w > 1e-9)
        wp = np.sort(w[pos])
        g4_spread = float((wp[3] - wp[0]) / np.mean(wp[:4]))

        C_vac = Z[:, neg] @ Z[:, neg].conj().T
        perims, ents = [], []
        for r in range(1, max_d):
            cap = np.flatnonzero(d0 <= r)
            if 4 <= len(cap) <= n - 4:
                in_cap = np.zeros(n, dtype=bool)
                in_cap[cap] = True
                perims.append(int(np.sum(in_cap[ei] != in_cap[ej])))
                ew = np.clip(np.linalg.eigvalsh(C_vac[np.ix_(cap, cap)]), 1e-15, 1.0 - 1e-15)
                ents.append(float(-np.sum(ew * np.log(ew) + (1.0 - ew) * np.log(1.0 - ew))))
        r_area = float(np.corrcoef(perims, ents)[0, 1])

        cur = np.zeros(n, dtype=complex)
        cur[0] = 1.0
        P = np.zeros((30, n))
        P[0] = np.abs(cur) ** 2
        for t in range(1, 30):
            cur = U @ cur
            P[t] = np.abs(cur) ** 2
        focus = float(np.max(P[:, anti].mean(axis=1)) / max(np.max(P[:, equa].mean(axis=1)), 1e-15))
        t_anti = int(np.argmax(P[:, anti].mean(axis=1)))
        t_e = np.arange(1, max(4, t_anti // 2 + 1), dtype=float)
        rms = 0.5 * float(np.polyfit(np.log(t_e), np.log([float(np.dot(P[int(t)], d0 ** 2)) for t in t_e]), 1)[0])

        U_pos, U_neg = Z[:, pos], Z[:, neg]
        dE = w[pos][:, None] - w[neg][None, :]
        chi_l, k_l = [], []
        start = 1
        for ell in range(1, 6):
            cnt = 2 * ell + 1
            k_l.append(math.sqrt(float(np.mean(L_vals[start : start + cnt]))))
            acc = sum(
                float(np.sum(2.0 * (np.abs(U_pos.conj().T @ (L_vecs[:, c : c + 1] * U_neg)) ** 2) / dE))
                for c in range(start, start + cnt)
            )
            chi_l.append(acc / cnt)
            start += cnt
        coul = float(np.corrcoef([1.0 / c for c in chi_l], [1.0 / k for k in k_l])[0, 1])

        g_val = None
        if name in ("A1_single_pass_pi8", "U0_canonical_cyclic_pi24"):
            U1 = law.build_seam_qca_unitary(n, ei, ej, layers, theta_half=th_override, u1_angles=ph1, n_cycles=1)
            U2m = law.build_seam_qca_unitary(n, ei, ej, layers, theta_half=th_override, u1_angles=ph2, n_cycles=1)
            e1 = -np.angle(np.diag(schur(U1, output="complex")[0])) / dt
            e2 = -np.angle(np.diag(schur(U2m, output="complex")[0])) / dt
            i1 = np.argsort(np.abs(e1))
            z1 = e1[i1[:2]]
            gap1 = float(np.min(np.abs(e1[i1[2:]] - float(np.mean(z1)))))
            z2 = e2[np.argsort(np.abs(e2))[:4]]
            g_val = round(float(2.0 * (1.0 - ((float(np.mean(z2)) - float(np.mean(z1))) ** 2) / (gap1 ** 2))), 6)

        unmod_results[name] = {
            "dirac_sea": int(len(neg)),
            "g4_multiplet_spread": round(g4_spread, 5),
            "area_law_r": round(r_area, 5),
            "antipode_focus": round(focus, 2),
            "rms_exponent": round(rms, 4),
            "bulk_3d_coulomb_r": round(coul, 5),
            "gyromagnetic_g": g_val,
        }

    # 3. Zero-coordinate combinatorial Spin(2) local seam QCA family (+C^2_spin)
    g_d1 = load_intrinsic_sphere(2, use_yamabe=False)
    g_d1b = load_intrinsic_sphere(2, use_yamabe=True)
    spin2_results = {}
    for label, g_obj, wr in (
        ("A5_D1_noYam_r1", g_d1, 1.0),
        ("A6_D1b_Yam_r1", g_d1b, 1.0),
        ("A7_D1b_r0_ctrl", g_d1b, 0.0),
    ):
        dt_r = 0.4
        U, a_mean = _build_spin2_seam_qca(g_obj, ei, ej, layers, wilson_r=wr, dt_round=dt_r, n_cycles=1)
        T, Z = schur(U, output="complex")
        w = -np.angle(np.diag(T)) / (dt_r * a_mean)
        neg = np.flatnonzero(w < 0.0)
        pos = np.flatnonzero(w > 0.0)
        wp = np.sort(w[pos])
        e1_m = float(np.mean(wp[:2]))
        r1 = wp[:2] / e1_m
        r2 = wp[2:6] / e1_m
        r3 = wp[6:12] / e1_m
        so3_err = max(
            float(np.max(np.abs(r1 - 1.0))),
            float(np.max(np.abs(r2 - 2.0))) / 2.0,
            float(np.max(np.abs(r3 - 3.0))) / 3.0,
        )

        C_vac = Z[:, neg] @ Z[:, neg].conj().T
        perims, ents = [], []
        for r in range(1, max_d):
            cap = np.flatnonzero(d0 <= r)
            if 4 <= len(cap) <= n - 4:
                in_cap = np.zeros(n, dtype=bool)
                in_cap[cap] = True
                perims.append(int(np.sum(in_cap[ei] != in_cap[ej])))
                idx2 = np.concatenate([2 * cap, 2 * cap + 1])
                ew = np.clip(np.linalg.eigvalsh(C_vac[np.ix_(idx2, idx2)]), 1e-15, 1.0 - 1e-15)
                ents.append(float(-np.sum(ew * np.log(ew) + (1.0 - ew) * np.log(1.0 - ew))))
        r_area = float(np.corrcoef(perims, ents)[0, 1])

        cur = np.zeros(2 * n, dtype=complex)
        cur[0] = 1.0
        P = np.zeros((45, n))
        P[0] = np.abs(cur[0::2]) ** 2 + np.abs(cur[1::2]) ** 2
        for t in range(1, 45):
            cur = U @ cur
            P[t] = np.abs(cur[0::2]) ** 2 + np.abs(cur[1::2]) ** 2
        t_anti = int(np.argmax(P[:, anti].mean(axis=1)))
        focus = float(np.max(P[:, anti].mean(axis=1)) / max(np.max(P[:, equa].mean(axis=1)), 1e-15))
        t_e = np.arange(1, max(4, t_anti // 2 + 1), dtype=float)
        rms = 0.5 * float(np.polyfit(np.log(t_e), np.log([float(np.dot(P[int(t)], d0 ** 2)) for t in t_e]), 1)[0])

        U1, _ = _build_spin2_seam_qca(g_obj, ei, ej, layers, wilson_r=wr, dt_round=dt_r, n_cycles=1, u1_angles=ph1)
        w1 = np.sort(np.abs(-np.angle(np.diag(schur(U1, output="complex")[0])) / (dt_r * a_mean)))
        g_val = float(2.0 * (1.0 - (w1[0] / w1[1]) ** 2))

        spin2_results[label] = {
            "dirac_sea": int(len(neg)),
            "expected_sea": n,
            "so3_dirac_multiplet_err": round(so3_err, 5),
            "r1_j_half": [round(float(x), 4) for x in r1],
            "r2_j_three_halves": [round(float(x), 4) for x in r2],
            "area_law_r": round(r_area, 5),
            "antipode_focus": round(focus, 2),
            "rms_exponent": round(rms, 4),
            "gyromagnetic_g": round(g_val, 5),
        }

    # 4. Local cooling from T = infinity
    cooling = run_cooling_from_infinite_temperature()

    out = {
        "level": 2,
        "n_cells": n,
        "classical_control": classical_ctrl,
        "unmodified_12port_cell_qca": unmod_results,
        "zero_coord_spin2_seam_qca": spin2_results,
        "local_cooling_from_T_inf": cooling,
    }
    if write_receipt:
        (HERE / "search_receipt.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    res = run()
    print("[Classical control]", res["classical_control"])
    for k, v in res["unmodified_12port_cell_qca"].items():
        print(f"[Unmodified {k:24s}] sea={v['dirac_sea']}, G4={100*v['g4_multiplet_spread']:.2f}%, area={v['area_law_r']}, focus={v['antipode_focus']}x, RMS={v['rms_exponent']}, Coul={v['bulk_3d_coulomb_r']}, g={v['gyromagnetic_g']}")
    for k, v in res["zero_coord_spin2_seam_qca"].items():
        print(f"[Spin(2)    {k:24s}] sea={v['dirac_sea']}/{v['expected_sea']}, SO3_err={100*v['so3_dirac_multiplet_err']:.2f}%, area={v['area_law_r']}, focus={v['antipode_focus']}x, RMS={v['rms_exponent']}, g={v['gyromagnetic_g']}")
    for k, v in res["local_cooling_from_T_inf"].items():
        print(f"[Cooling    {k:24s}] E/E_gs={v['energy_fraction_of_gs']}, fid_gs={v['gs_fidelity_final']}, S/S_max={v['entropy_over_S_max']}, cptp={v['cptp_err']}")
