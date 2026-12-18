"""Experiment 5: Exact U(1) gauge+matter dynamics vs v5 tree confinement on a Level 2 9-cell 2-plaquette patch."""
from __future__ import annotations

import json
from collections import deque
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam_v6.geometry import load_sphere

HERE = Path(__file__).resolve().parent


def extract_level2_two_plaquette_patch():
    g = load_sphere(2)
    loops = g["corner_loops"]
    nb = g["nb"]

    pent = next(lp for lp in loops if len(lp) == 5)
    pent_set = set(pent)
    hex_lp = next(lp for lp in loops if len(lp) == 6 and len(pent_set.intersection(lp)) == 2)

    patch_global = sorted(pent_set.union(hex_lp))
    assert len(patch_global) == 9
    g2l = {c: i for i, c in enumerate(patch_global)}
    pent_l = [g2l[c] for c in pent]
    hex_l = [g2l[c] for c in hex_lp]

    edge_set = set()
    for c in patch_global:
        u = g2l[c]
        for nbr in nb[c]:
            if int(nbr) in g2l:
                v = g2l[int(nbr)]
                if u < v:
                    edge_set.add((u, v))
    edges = sorted(edge_set)
    assert len(edges) == 10
    e_idx = {e: k for k, e in enumerate(edges)}

    def loop_vec(seq):
        vec = np.zeros(len(edges), dtype=int)
        m = len(seq)
        for i in range(m):
            a, b = seq[i], seq[(i + 1) % m]
            if (a, b) in e_idx:
                vec[e_idx[(a, b)]] += 1
            else:
                vec[e_idx[(b, a)]] -= 1
        return vec

    l1, l2 = loop_vec(pent_l), loop_vec(hex_l)
    shared = np.flatnonzero((l1 != 0) & (l2 != 0))
    assert len(shared) == 1
    sh_e = int(shared[0])
    if l1[sh_e] * l2[sh_e] > 0:
        l2 = -l2

    c1 = int(np.flatnonzero((l1 != 0) & (l2 == 0))[0])
    c2 = int(np.flatnonzero((l2 != 0) & (l1 == 0))[0])
    if l1[c1] < 0:
        l1, l2 = -l1, -l2
    if l2[c2] < 0:
        u, v = edges[c2]
        edges[c2] = (v, u)
        l2[c2] = +1
    assert l1[c1] == 1 and l1[c2] == 0 and l2[c2] == 1 and l2[c1] == 0

    inc = np.zeros((9, 10), dtype=int)
    for k, (u, v) in enumerate(edges):
        inc[u, k] = +1
        inc[v, k] = -1
    assert np.all(inc @ l1 == 0) and np.all(inc @ l2 == 0)

    tree_edges = [k for k in range(10) if k not in (c1, c2)]
    adj_tree = [[] for _ in range(9)]
    for k in tree_edges:
        u, v = edges[k]
        adj_tree[u].append((v, k, +1))
        adj_tree[v].append((u, k, -1))
    adj_full = [[] for _ in range(9)]
    for u, v in edges:
        adj_full[u].append(v)
        adj_full[v].append(u)

    def bfs_dist(adj_list):
        D = np.zeros((9, 9), dtype=int)
        for s in range(9):
            dist = [-1] * 9
            dist[s] = 0
            q = deque([s])
            while q:
                u = q.popleft()
                for item in adj_list[u]:
                    w = item[0] if isinstance(item, tuple) else item
                    if dist[w] < 0:
                        dist[w] = dist[u] + 1
                        q.append(w)
            D[s] = dist
        return D

    D_full = bfs_dist(adj_full)
    D_tree = bfs_dist(adj_tree)

    E_tree = np.zeros((9, 9, 10), dtype=int)
    for xp in range(9):
        parent = {xp: None}
        q = deque([xp])
        while q:
            u = q.popleft()
            for w, k, sgn in adj_tree[u]:
                if w not in parent:
                    parent[w] = (u, k, sgn)
                    q.append(w)
        for xm in range(9):
            cur = xm
            while parent[cur] is not None:
                u, k, sgn = parent[cur]
                E_tree[xp, xm, k] += sgn
                cur = u
            q_vec = np.zeros(9, dtype=int)
            q_vec[xp] += 1
            q_vec[xm] -= 1
            assert np.all(inc @ E_tree[xp, xm] == q_vec)

    return dict(
        patch_global=patch_global,
        pent_local=pent_l,
        hex_local=hex_l,
        edges=edges,
        shared_edge=sh_e,
        chords=(c1, c2),
        tree_edges=tree_edges,
        l1=l1,
        l2=l2,
        inc=inc,
        D_full=D_full,
        D_tree=D_tree,
        E_tree=E_tree,
    )


def run_test_5a_pure_gauge(patch: dict, E_max: int = 5):
    l1, l2 = patch["l1"], patch["l2"]
    ms = np.arange(-E_max, E_max + 1, dtype=int)
    nm = len(ms)
    dim = nm * nm
    idx = lambda i1, i2: i1 * nm + i2

    diag_E2 = np.zeros(dim, dtype=float)
    pent_only = (l1 != 0) & (l2 == 0)
    hex_only = (l2 != 0) & (l1 == 0)
    E2_hex = np.zeros(dim, dtype=float)
    for i1, m1 in enumerate(ms):
        for i2, m2 in enumerate(ms):
            E = m1 * l1 + m2 * l2
            diag_E2[idx(i1, i2)] = float(np.sum(E * E))
            E2_hex[idx(i1, i2)] = float(np.sum(E[hex_only] ** 2))

    C1 = np.zeros((dim, dim), dtype=float)
    C2 = np.zeros((dim, dim), dtype=float)
    for i1 in range(nm):
        for i2 in range(nm):
            a = idx(i1, i2)
            if i1 + 1 < nm:
                b = idx(i1 + 1, i2)
                C1[a, b] = C1[b, a] = 0.5
            if i2 + 1 < nm:
                b = idx(i1, i2 + 1)
                C2[a, b] = C2[b, a] = 0.5

    rows = []
    for beta in (0.0, 0.5, 1.5, 3.0, 6.0):
        H = 0.5 * np.diag(diag_E2) - beta * (C1 + C2)
        evals, evecs = eigh(H)
        gs = evecs[:, 0]
        psi0 = (C1 @ gs) - float(gs @ (C1 @ gs)) * gs
        psi0 /= np.linalg.norm(psi0)
        gs_E2_hex = float(np.sum((gs ** 2) * E2_hex))
        gs_C2 = float(gs @ (C2 @ gs))
        max_dE_hex, max_dC2 = 0.0, 0.0
        c0 = evecs.T @ psi0
        for t in np.linspace(0.0, 12.0, 121):
            psi_t = evecs @ (np.exp(-1j * evals * t) * c0)
            p = np.abs(psi_t) ** 2
            max_dE_hex = max(max_dE_hex, float(np.sum(p * E2_hex)) - gs_E2_hex)
            max_dC2 = max(max_dC2, abs(float(np.real(psi_t.conj() @ (C2 @ psi_t))) - gs_C2))
        rows.append(
            dict(
                beta=beta,
                gap_E1_E0=round(float(evals[1] - evals[0]), 5),
                gs_cos_Phi1=round(float(gs @ (C1 @ gs)), 5),
                gs_cos_Phi2=round(float(gs_C2), 5),
                peak_radiated_dE_hex=round(max_dE_hex, 5),
                peak_radiated_dcosPhi2=round(max_dC2, 5),
            )
        )
    return rows


def run_test_5b_static_potential(patch: dict, E_max: int = 4):
    l1, l2 = patch["l1"], patch["l2"]
    E_tree, D_full, D_tree = patch["E_tree"], patch["D_full"], patch["D_tree"]
    ms = np.arange(-E_max, E_max + 1, dtype=int)
    nm = len(ms)
    dim = nm * nm
    idx = lambda i1, i2: i1 * nm + i2

    C12 = np.zeros((dim, dim), dtype=float)
    for i1 in range(nm):
        for i2 in range(nm):
            a = idx(i1, i2)
            if i1 + 1 < nm:
                b = idx(i1 + 1, i2)
                C12[a, b] = C12[b, a] = 0.5
            if i2 + 1 < nm:
                b = idx(i1, i2 + 1)
                C12[a, b] = C12[b, a] = 0.5

    u0 = patch["edges"][patch["shared_edge"]][0]

    def gs_energy_for_pair(xp, xm, beta):
        diag = np.zeros(dim, dtype=float)
        et = E_tree[xp, xm]
        for i1, m1 in enumerate(ms):
            for i2, m2 in enumerate(ms):
                E = et + m1 * l1 + m2 * l2
                diag[idx(i1, i2)] = 0.5 * float(np.sum(E * E))
        w, v = eigh(np.diag(diag) - beta * C12)
        p = v[:, 0] ** 2
        E_mean = np.zeros(10, dtype=float)
        for i1, m1 in enumerate(ms):
            for i2, m2 in enumerate(ms):
                E_mean += p[idx(i1, i2)] * (et + m1 * l1 + m2 * l2)
        return float(w[0]), float(np.max(np.abs(E_mean)))

    out = {}
    for beta in (0.0, 1.0, 2.5, 5.0):
        E_vac, _ = gs_energy_for_pair(u0, u0, beta)
        by_d = {}
        for x in range(9):
            d = int(D_full[u0, x])
            if d == 0:
                continue
            E_pair, max_f = gs_energy_for_pair(u0, x, beta)
            by_d.setdefault(d, []).append((E_pair - E_vac, 0.5 * float(D_tree[u0, x]), max_f))
        out[str(beta)] = {
            str(d): dict(
                V_tree=round(float(np.mean([z[1] for z in by_d[d]])), 5),
                V_cyclic=round(float(np.mean([z[0] for z in by_d[d]])), 5),
                ratio_cyc_to_tree=round(
                    float(np.mean([z[0] for z in by_d[d]]) / np.mean([z[1] for z in by_d[d]])), 4
                ),
                max_single_seam_flux=round(float(np.mean([z[2] for z in by_d[d]])), 4),
            )
            for d in sorted(by_d)
        }
    return out


def build_matter_gauge_hamiltonian(
    patch: dict,
    kappa_E: float,
    beta: float,
    lam_M: float = 1.0,
    mu_0: float = 0.0,
    E_max: int = 3,
    tree_only: bool = False,
):
    edges = patch["edges"]
    c1, c2 = patch["chords"]
    l1, l2 = patch["l1"], patch["l2"]
    E_tree = patch["E_tree"]
    ms = np.array([0], dtype=int) if tree_only else np.arange(-E_max, E_max + 1, dtype=int)
    active_edges = patch["tree_edges"] if tree_only else list(range(len(edges)))
    nm = len(ms)
    dim = 81 * nm * nm
    s_idx = lambda xp, xm, i1, i2: ((xp * 9 + xm) * nm + i1) * nm + i2

    rows, cols, vals = [], [], []
    for xp in range(9):
        for xm in range(9):
            et = E_tree[xp, xm]
            contact_pen = (2.0 * mu_0) if (xp == xm) else 0.0
            for i1, m1 in enumerate(ms):
                for i2, m2 in enumerate(ms):
                    st = s_idx(xp, xm, i1, i2)
                    E = et + m1 * l1 + m2 * l2
                    rows.append(st)
                    cols.append(st)
                    vals.append(0.5 * kappa_E * float(np.sum(E * E)) + contact_pen)
                    if (not tree_only) and beta != 0.0:
                        if i1 + 1 < nm:
                            st2 = s_idx(xp, xm, i1 + 1, i2)
                            rows.extend([st, st2])
                            cols.extend([st2, st])
                            vals.extend([-0.5 * beta, -0.5 * beta])
                        if i2 + 1 < nm:
                            st2 = s_idx(xp, xm, i1, i2 + 1)
                            rows.extend([st, st2])
                            cols.extend([st2, st])
                            vals.extend([-0.5 * beta, -0.5 * beta])

    for k in active_edges:
        u, v = edges[k]
        d1 = -1 if k == c1 else 0
        d2 = -1 if k == c2 else 0
        for xm in range(9):
            for i1 in range(nm):
                ni1 = i1 + d1
                if not (0 <= ni1 < nm):
                    continue
                for i2 in range(nm):
                    ni2 = i2 + d2
                    if not (0 <= ni2 < nm):
                        continue
                    a, b = s_idx(u, xm, i1, i2), s_idx(v, xm, ni1, ni2)
                    rows.extend([a, b])
                    cols.extend([b, a])
                    vals.extend([-lam_M, -lam_M])
        for xp in range(9):
            for i1 in range(nm):
                ni1 = i1 - d1
                if not (0 <= ni1 < nm):
                    continue
                for i2 in range(nm):
                    ni2 = i2 - d2
                    if not (0 <= ni2 < nm):
                        continue
                    a, b = s_idx(xp, u, i1, i2), s_idx(xp, v, ni1, ni2)
                    rows.extend([a, b])
                    cols.extend([b, a])
                    vals.extend([-lam_M, -lam_M])

    H = coo_matrix((vals, (rows, cols)), shape=(dim, dim)).tocsr()
    asym = float(np.abs((H - H.T).data).max()) if (H - H.T).nnz else 0.0
    assert asym < 1e-12
    return H, ms


def run_test_5c_dynamics(patch: dict, E_max: int = 3):
    u0, v0 = patch["edges"][patch["shared_edge"]]
    D_full = patch["D_full"]
    configs = [
        ("v5_acyclic_tree_kE6", dict(kappa_E=6.0, beta=0.0, lam_M=1.0, mu_0=0.0, tree_only=True)),
        ("branch1_cyclic_kE6_b0", dict(kappa_E=6.0, beta=0.0, lam_M=1.0, mu_0=0.0, tree_only=False)),
        ("branch1_cyclic_kE6_b6", dict(kappa_E=6.0, beta=6.0, lam_M=1.0, mu_0=0.0, tree_only=False)),
        ("branch1_cyclic_kE6_b15", dict(kappa_E=6.0, beta=15.0, lam_M=1.0, mu_0=0.0, tree_only=False)),
        ("branch1_weak_kE0.5_b3", dict(kappa_E=0.5, beta=3.0, lam_M=1.0, mu_0=0.0, tree_only=False)),
        ("branch2_globalU1_mu0", dict(kappa_E=0.0, beta=0.0, lam_M=1.0, mu_0=0.0, tree_only=False)),
        ("branch2_globalU1_mu3", dict(kappa_E=0.0, beta=0.0, lam_M=1.0, mu_0=3.0, tree_only=False)),
    ]

    results = {}
    times = np.linspace(0.0, 10.0, 41)
    dt = float(times[1] - times[0])
    for name, kw in configs:
        H, ms = build_matter_gauge_hamiltonian(patch, E_max=E_max, **kw)
        nm = len(ms)
        zero_m = int(np.argmin(np.abs(ms)))
        dim = H.shape[0]
        psi0 = np.zeros(dim, dtype=complex)
        if kw["tree_only"] or kw["beta"] == 0.0:
            psi0[((u0 * 9 + v0) * nm + zero_m) * nm + zero_m] = 1.0
        else:
            n_loop = nm * nm
            sub = np.arange(((u0 * 9 + v0) * n_loop), ((u0 * 9 + v0 + 1) * n_loop))
            _, v_sub = eigh(H[sub, :][:, sub].toarray())
            psi0[sub] = v_sub[:, 0]

        d_vec = np.zeros(dim, dtype=float)
        far_mask = np.zeros(dim, dtype=float)
        loop_act = np.zeros(dim, dtype=float)
        for xp in range(9):
            for xm in range(9):
                d_val = float(D_full[xp, xm])
                for i1, m1 in enumerate(ms):
                    for i2, m2 in enumerate(ms):
                        st = ((xp * 9 + xm) * nm + i1) * nm + i2
                        d_vec[st] = d_val
                        if d_val >= 3.0:
                            far_mask[st] = 1.0
                        loop_act[st] = float(m1 * m1 + m2 * m2)

        psi = psi0.copy()
        d_hist, far_hist, loop_hist = [], [], []
        for step in range(len(times)):
            if step > 0:
                psi = expm_multiply(-1j * dt * H, psi)
            p = np.abs(psi) ** 2
            d_hist.append(float(np.dot(p, d_vec)))
            far_hist.append(float(np.dot(p, far_mask)))
            loop_hist.append(float(np.dot(p, loop_act)))

        results[name] = dict(
            dim=dim,
            mean_separation=round(float(np.mean(d_hist[1:])), 4),
            peak_separation=round(float(np.max(d_hist)), 4),
            mean_P_far_d_ge_3=round(float(np.mean(far_hist[1:])), 4),
            peak_P_far_d_ge_3=round(float(np.max(far_hist)), 4),
            delta_loop_flux_rms=round(float(np.max(loop_hist) - loop_hist[0]), 4),
        )
    return results


def run(write_receipt: bool = True):
    patch = extract_level2_two_plaquette_patch()
    out = dict(
        patch_cells_level2=patch["patch_global"],
        pentagon_local=patch["pent_local"],
        hexagon_local=patch["hex_local"],
        shared_seam=list(patch["edges"][patch["shared_edge"]]),
        test_5a_pure_gauge=run_test_5a_pure_gauge(patch, E_max=5),
        test_5b_static_potential=run_test_5b_static_potential(patch, E_max=4),
        test_5c_dynamics=run_test_5c_dynamics(patch, E_max=3),
    )
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    r = run()
    print("5A beta=6 radiated dE_hex:", r["test_5a_pure_gauge"][-1]["peak_radiated_dE_hex"])
    print("5C tree vs weak P(d>=3):", r["test_5c_dynamics"]["v5_acyclic_tree_kE6"]["mean_P_far_d_ge_3"], r["test_5c_dynamics"]["branch1_weak_kE0.5_b3"]["mean_P_far_d_ge_3"])
