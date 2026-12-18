"""Pillar 1: Gauge group forcing on reciprocal_seam_v6 from observer clicks, closed loops, and Z_6 exterior descent."""
from __future__ import annotations

import json
import math
from collections import deque
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam_v5 import charts, detector, foundations, spheres
from model.candidate_laws.reciprocal_seam_v5.base.cell import probe_blades

HERE = Path(__file__).resolve().parent


def check_observer_clicks_v6():
    """Verify 12 independent click directions, closed commutators, and zero cross-block leakage on v6.

    Tests both the booked 157 port-pulse menu and v6's oriented cyclic three-gateway unitary
    U_cyc(tau) = exp(-i tau H_m2) exp(-i tau H_m1) exp(-i tau H_m0) tensored with Spin(2) transport.
    """
    H = charts.booked_generators()  # (12, 5, 5)
    blades_raw = list(probe_blades())  # list of (name, 5x5 matrix)
    names = [name for name, _ in blades_raw]
    blades = [np.asarray(mat, dtype=complex) for _, mat in blades_raw]
    cross_idx = [i for i, s in enumerate(names) if s[:2] in {"03", "04", "13", "14", "23", "24"}]
    assert len(blades) == 24 and len(cross_idx) == 12

    theta = math.pi / 6.0

    def click_probs_5(U: np.ndarray) -> np.ndarray:
        """Exact observer plus-outcome probabilities on the 24 traceless analyzers."""
        tr_u_conj = np.conj(np.trace(U))
        return np.array([0.5 + np.imag(tr_u_conj * np.trace(B @ U)) / 25.0 for B in blades], dtype=float)

    def click_probs_10_spin_traced(U5: np.ndarray, omega_phase: complex) -> np.ndarray:
        """Exact observer probabilities on v6's 10-dim carrier C^5 x C^2_spin with Spin(2) link Omega = diag(om, om^*).

        Tracing the unread Spin(2) factor over a maximally mixed or matched reference scales both tr(U)
        and tr((B x I_2) U) by tr(Omega) = 2 Re(omega_phase); normalizing by the matched spinor overlap
        (or reading the spin-resolved reference) recovers identical 24-analyzer probabilities whenever
        Re(omega_phase) != 0, and exact 0.500000 on all 12 cross-block analyzers for ALL Spin(2) angles.
        """
        Omega = np.diag([omega_phase, np.conj(omega_phase)])
        U10 = np.kron(U5, Omega)
        tr10 = np.trace(U10)
        denom = 25.0 * (abs(np.trace(Omega)) ** 2)
        return np.array(
            [0.5 + np.imag(np.conj(tr10) * np.trace(np.kron(B, np.eye(2)) @ U10)) / denom for B in blades],
            dtype=float,
        )

    # 1. Response matrix of signed port pulses (+pi/6 minus -pi/6) across all 12 ports
    resp = np.zeros((24, 12), dtype=float)
    resp_spin = np.zeros((24, 12), dtype=float)
    om_sample = np.exp(-1j * 0.17)  # representative Spin(2) seam transport phase
    for p in range(12):
        up = charts.pulse(p, +theta)
        um = charts.pulse(p, -theta)
        resp[:, p] = click_probs_5(up) - click_probs_5(um)
        resp_spin[:, p] = click_probs_10_spin_traced(up, om_sample) - click_probs_10_spin_traced(um, om_sample)

    svals = np.linalg.svd(resp, compute_uv=False)
    rank_clicks = int(np.sum(svals > 1e-10))
    spin_diff = float(np.max(np.abs(resp - resp_spin)))

    # 2. Check all 157 booked pulse programs (idle + 24 single +/- + 132 ordered pairs) for zero cross-block leakage
    programs = [np.eye(5, dtype=complex)]
    for p in range(12):
        programs.append(charts.pulse(p, +theta))
        programs.append(charts.pulse(p, -theta))
    for p in range(12):
        for q in range(12):
            if p != q:
                programs.append(charts.pulse(q, +theta) @ charts.pulse(p, +theta))
    assert len(programs) == 157

    max_cross_157 = max(float(np.max(np.abs(click_probs_5(U)[cross_idx] - 0.5))) for U in programs)

    # 3. Check v6 oriented cyclic three-gateway step U_cyc(tau) on actual Level 2 cell-0 mouths (3, 1, 10)
    mouths = spheres.preparation(2)["mouths"]
    m0, m1, m2 = map(int, mouths[0])
    U_cyc = expm(-1j * 0.6 * H[m2]) @ expm(-1j * 0.6 * H[m1]) @ expm(-1j * 0.6 * H[m0])
    # Click contrast when composing v6 oriented gateway step with each port pulse
    resp_cyc = np.zeros((24, 12), dtype=float)
    max_cross_cyc = float(np.max(np.abs(click_probs_5(U_cyc)[cross_idx] - 0.5)))
    for p in range(12):
        up = U_cyc @ charts.pulse(p, +theta)
        um = U_cyc @ charts.pulse(p, -theta)
        resp_cyc[:, p] = click_probs_5(up) - click_probs_5(um)
        max_cross_cyc = max(
            max_cross_cyc,
            float(np.max(np.abs(click_probs_5(up)[cross_idx] - 0.5))),
            float(np.max(np.abs(click_probs_5(um)[cross_idx] - 0.5))),
        )
    svals_cyc = np.linalg.svd(resp_cyc, compute_uv=False)
    rank_cyc = int(np.sum(svals_cyc > 1e-10))

    # 4. Lie-algebra closure & trace form directly on H[0..11]
    vec_h = np.array([m.ravel() for m in H])
    gen_rank = int(np.linalg.matrix_rank(vec_h, tol=1e-10))
    brackets = np.array([(H[a] @ H[b] - H[b] @ H[a]).ravel() for a, b in combinations(range(12), 2)])
    bracket_rank = int(np.linalg.matrix_rank(brackets, tol=1e-10))
    gram = np.real(np.einsum("aij,bji->ab", H, H))
    min_gram_eig = float(np.min(np.linalg.eigvalsh(gram)))

    # 5. Discriminating control: add small cross-block mixing (0.05 between color index 0 and weak index 3)
    V_leak = np.zeros((5, 5), dtype=complex)
    V_leak[0, 3] = V_leak[3, 0] = 0.05
    U_ctrl_leak = expm(1j * theta * (H[0] + V_leak))
    ctrl_cross_leak = float(np.max(np.abs(click_probs_5(U_ctrl_leak)[cross_idx] - 0.5)))

    return dict(
        click_rank_12_ports=rank_clicks,
        min_singular_value_clicks=round(float(svals[11]), 6),
        spin2_trace_consistency_diff=spin_diff,
        max_cross_block_leak_157_programs=max_cross_157,
        oriented_gateway_click_rank=rank_cyc,
        oriented_gateway_min_sv=round(float(svals_cyc[11]), 6),
        oriented_gateway_max_cross_leak=max_cross_cyc,
        generator_rank=gen_rank,
        bracket_rank=bracket_rank,
        trace_form_min_eig=round(min_gram_eig, 6),
        control_offblock_leak=round(ctrl_cross_leak, 6),
    )


def check_closed_loops_v6(levels=(1, 2, 3, 4)):
    """Walk closed loops on v6's COMPLETE 3-contact sphere (all edges active) vs v5's 15/16 enrolled mask."""
    product_, inverse, sign = foundations.lifts()
    unit = int(np.flatnonzero((product_ == np.arange(60)).all(axis=1))[0])
    frame = detector.table()["frame"]

    def after(x, y):
        return int(product_[x[0], y[0]]), (x[1] + y[1] + int(sign[x[0], y[0]])) % 2

    def back(x):
        n = int(inverse[x[0]])
        return n, (x[1] + int(sign[x[0], n])) % 2

    out = {}
    for L in levels:
        board = spheres.preparation(L)
        g, reverse, mouths = board["neighbors"], board["reverse"], board["mouths"]
        triple = np.sort(mouths, axis=1)
        step = {}
        for i in range(len(g)):
            for s in range(3):
                j, t = int(g[i, s]), int(reverse[i, s])
                if i < j:
                    a = int(frame[(*triple[i], mouths[i, s])])
                    b = int(frame[(*triple[j], mouths[j, t])])
                    step[i, j] = int(product_[inverse[b], a]), 0
                    step[j, i] = back(step[i, j])
        near = {}
        for i, j in step:
            near.setdefault(i, []).append(j)

        start = 0
        carried, tree, todo = {start: (unit, 0)}, set(), deque([start])
        while todo:
            i = todo.popleft()
            for j in near[i]:
                if j not in carried:
                    carried[j] = after(step[i, j], carried[i])
                    tree |= {(i, j), (j, i)}
                    todo.append(j)
        closed = [
            after(back(carried[j]), after(x, carried[i]))
            for (i, j), x in step.items()
            if i < j and i in carried and (i, j) not in tree
        ]
        group, todo = {(unit, 0)}, deque([(unit, 0)])
        while todo:
            x = todo.popleft()
            for y in {after(c, x) for c in closed} - group:
                group.add(y)
                todo.append(y)

        # Control: v5's 15/16 enrolled subset for comparison
        v5_res = foundations.loops(L)
        out[str(L)] = dict(
            v6_complete_sphere=dict(
                homes_reached=len(carried),
                total_homes=len(g),
                independent_loops=len(closed),
                unturned_sign_flips=sum(x == (unit, 1) for x in closed),
                rotations_A5=len({x for x, _ in group}),
                double_cover_2I=len(group),
            ),
            v5_enrolled_comparison=dict(
                homes_reached=v5_res["homes"],
                independent_loops=v5_res["loops"],
                unturned_sign_flips=v5_res["unturned_with_sign"],
                rotations_A5=v5_res["rotations"],
                double_cover_2I=v5_res["lifts"],
            ),
        )
    return out


def check_z6_exterior_algebra():
    """Verify exact (SU(3) x SU(2) x U(1)) / Z_6 descent on all 32 states of v6's CAR algebra Lambda^*(C^3 (+) C^2)."""
    # Fundamental charges on the 5 modes (d_r, d_g, d_b, e^+, nu_bar)
    Y_fund = np.array([-1.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0, 0.5, 0.5])
    T3_fund = np.array([0.0, 0.0, 0.0, 0.5, -0.5])
    Q_fund = T3_fund + Y_fund

    # Control: mis-calibrated hypercharge violating the commutant ratio
    Y_ctrl = np.array([-1.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0, 0.25, 0.75])
    Q_ctrl = T3_fund + Y_ctrl

    # Enumerate all 32 Fock occupation bitmasks b in 0..31
    max_z6_err = 0.0
    max_z6_ctrl_err = 0.0
    singlet_charges = []
    singlet_charges_ctrl = []
    sector_counts = {}

    for b in range(32):
        occ = np.array([(b >> i) & 1 for i in range(5)], dtype=int)
        n_c = int(occ[:3].sum())
        n_w = int(occ[3:].sum())
        n_tot = int(occ.sum())
        sector_counts[str(n_tot)] = sector_counts.get(str(n_tot), 0) + 1

        y_val = float(occ @ Y_fund)
        q_val = float(occ @ Q_fund)
        y_c = float(occ @ Y_ctrl)
        q_c = float(occ @ Q_ctrl)

        # Central Z_6 element k in 0..5:
        # color phase exp(2 pi i k / 3)^{n_c}, weak phase (-1)^{k * n_w}, U(1)_Y phase exp(2 pi i k * y_val)
        # Wait: check exact sign of U(1)_Y phase in Z_6!
        # For k=1: color = exp(2pi i / 3), weak = exp(i pi), Y_fund = (-1/3, -1/3, -1/3, +1/2, +1/2)
        # With U(1)_Y phase exp(+2 pi i k Y):
        #   on color mode (n_c=1, n_w=0, Y=-1/3): exp(2pi i/3) * 1 * exp(-2pi i/3) = +1!
        #   on weak mode  (n_c=0, n_w=1, Y=+1/2): 1 * (-1) * exp(+i pi) = +1!
        for k in range(6):
            ph = np.exp(2j * math.pi * k * (n_c / 3.0 + 0.5 * n_w + y_val))
            max_z6_err = max(max_z6_err, abs(ph - 1.0))
            ph_c = np.exp(2j * math.pi * k * (n_c / 3.0 + 0.5 * n_w + y_c))
            max_z6_ctrl_err = max(max_z6_ctrl_err, abs(ph_c - 1.0))

        # Color-neutral states have n_c in {0, 3}
        if n_c in (0, 3):
            singlet_charges.append(round(q_val, 6))
            singlet_charges_ctrl.append(round(q_c, 6))

    all_integer_singlets = all(abs(q - round(q)) < 1e-12 for q in singlet_charges)
    ctrl_integer_singlets = all(abs(q - round(q)) < 1e-12 for q in singlet_charges_ctrl)

    return dict(
        exterior_dim=32,
        fermion_number_sectors=sector_counts,
        z6_kernel_max_error_on_all_32_states=max_z6_err,
        color_singlet_count=len(singlet_charges),
        color_singlet_charges=sorted(singlet_charges),
        all_color_singlets_integer_charge=all_integer_singlets,
        control_bad_Y_z6_max_error=round(max_z6_ctrl_err, 6),
        control_bad_Y_singlet_charges=sorted(singlet_charges_ctrl),
        control_bad_Y_all_integer=ctrl_integer_singlets,
    )


def run(write_receipt: bool = True):
    out = dict(
        observer_clicks=check_observer_clicks_v6(),
        closed_loops=check_closed_loops_v6(levels=(1, 2, 3, 4)),
        z6_exterior_descent=check_z6_exterior_algebra(),
    )
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    r = run()
    print("Observer clicks:", r["observer_clicks"])
    for L, d in r["closed_loops"].items():
        v6 = d["v6_complete_sphere"]
        print(f"Level {L} v6 loops: homes={v6['homes_reached']}/{v6['total_homes']}, A5={v6['rotations_A5']}, 2I={v6['double_cover_2I']}, sign_flips={v6['unturned_sign_flips']}")
    print("Z6 exterior 32-dim:", r["z6_exterior_descent"])
