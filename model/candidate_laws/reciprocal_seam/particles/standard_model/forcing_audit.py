"""Measure chart-lane agreement and the response visible to three different finite detector menus."""

import argparse
from itertools import combinations
import json
from math import log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from model.executable_model import carrier
from ...coupled.gauge import pointed_chart as charts
from .quark_channels import sheet

OUT = Path(__file__).with_name("forcing-audit.json")
SHOTS = 1 << 18


def flatten(g):
    return np.concatenate((g.real.ravel(), g.imag.ravel()))


def response():
    ops = sheet()[0]
    h = [(u - u.conj().T) / (2j * sin(pi / 6)) for u in ops]
    hv = []
    for v in h:
        u = np.zeros((7, 7), complex)
        u[1:6, 1:6] = v
        u[6, 6] = v[3:, 3:].trace()
        hv.append(u)
    design = np.stack([flatten(v) for v in hv], axis=1)
    witness = np.diag([0, 0, 0, 0, 0, 0, 1]).astype(complex)
    # Pair correlations are the native terminal assay on formed weak stocks.
    singlet = np.array([0, 1, -1, 0]) / sqrt(2)
    paulis = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    marginal = []
    corr = []
    for v in h:
        w = v[3:, 3:]
        tangents = [1j * (w @ a - a @ w) for a in paulis]
        marginal.append([float((np.trace(t) / 2).real) for t in tangents])
        corr.append(
            [
                float(np.vdot(singlet, np.kron(t, b) @ singlet).real)
                for t in tangents
                for b in paulis
            ]
        )

    def rank(mat):
        return int(np.linalg.matrix_rank(mat, tol=1e-10))

    assert (
        rank(design) == 12 and rank(np.column_stack((design, flatten(witness)))) == 13
    )
    assert rank(marginal) == 0 and rank(corr) == 3
    return ops, {
        "common_five_stock_rank": rank(np.stack([flatten(v) for v in h])),
        "lift_to_vacancy_single_and_double_rank": rank(design),
        "hypothetical_separately_driven_double_phase_rank": rank(
            np.column_stack((design, flatten(witness)))
        ),
        "formed_local_pauli_pointer_slope_rank": rank(marginal),
        "formed_two_end_pauli_pointer_slope_rank": rank(corr),
    }


def readers():
    seeds = list(np.eye(5, dtype=complex))
    labels = [str(i) for i in range(5)]
    for i, j in combinations(range(5), 2):
        for phase in (1, 1j):
            seeds.append((seeds[i] + phase * seeds[j]) / sqrt(2))
            labels.append(f"{i},{j},{phase}")
    return np.array(seeds), labels


def run():
    operations, rank = response()
    states, labels = readers()
    ps = np.array(
        [[(1 + np.vdot(s, u @ s).imag) / 2 for s in states] for u in operations]
    )
    proper = charts.proper_actions(carrier)
    identity = tuple(range(12))
    rng = np.random.default_rng(2026120344)
    panels = []
    coarse_route, coarse_direct, _ = charts.tables(carrier.federation(0), proper)
    inherited_coarse = coarse_direct
    for level in (1, 2):
        fine_route, fine_action, _ = charts.tables(carrier.federation(level), proper)
        inherited_fine, pairs = charts.directly_refine(
            coarse_route, inherited_coarse, fine_route, fine_action, identity
        )
        rows = []
        for p in pairs:
            left, right = map(
                np.array,
                (
                    p["directly_reselected_first_lane"],
                    p["directly_reselected_second_lane"],
                ),
            )
            # A simulated new copy at a common endpoint reads the same requested primitive and analyzer.
            delta = ps[left] - ps[right]
            port, analyzer = np.unravel_index(np.abs(delta).argmax(), delta.shape)
            probs = [ps[left[port], analyzer], ps[right[port], analyzer]]
            counts = rng.binomial(SHOTS, probs)
            root_action = inherited_coarse[tuple(p["coarse_pair"])][port]
            common = ps[root_action, analyzer]
            control = rng.binomial(SHOTS, [common, common])
            rows.append(
                {
                    "coarse_endpoints": p["coarse_pair"],
                    "two_subdivision_lanes": p["fine_lanes"],
                    "requested_port": int(port),
                    "receiving_state": labels[analyzer],
                    "mapped_direct_read_ports": [int(left[port]), int(right[port])],
                    "direct_signed_quadrature_plus": counts.tolist(),
                    "predicted_click_difference": round(float(probs[0] - probs[1]), 9),
                    "inherited_common_port": int(root_action),
                    "inherited_signed_quadrature_plus": control.tolist(),
                }
            )
        panels.append(
            {
                "fine_level": level,
                "rows": rows,
                "direct_closure_on_all_incidence_loops": charts.cycle_panel(
                    fine_route, fine_action, identity
                )[0],
                "inherited_closure_on_all_incidence_loops": charts.cycle_panel(
                    fine_route, inherited_fine, identity
                )[0],
            }
        )
        coarse_route, inherited_coarse = fine_route, inherited_fine
    # Preselection from theoretical scores precedes fresh counts. Bounds cover the two contrasts per row.
    bound = sqrt(log(2 * 2 * sum(len(p["rows"]) for p in panels) / 0.01) / SHOTS)
    for p in panels:
        for key in (
            "direct_signed_quadrature_plus",
            "inherited_signed_quadrature_plus",
        ):
            p[key + "_resolved"] = sum(
                abs(a - b) / SHOTS > bound for a, b in (row[key] for row in p["rows"])
            )
    return {
        "shots_per_lane": SHOTS,
        "seed": 2026120344,
        "ranks": rank,
        "joint_99_percent_difference_bound": round(bound, 9),
        "scope": "Fresh calibrated five-level signed-quadrature comparisons under two specified incidence-chart routing choices. These are instrumentation controls on known geometry. Archival material history acceptance and arbitrary-refinement closure are separate predicates.",
        "panels": panels,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    packed = json.dumps(run(), separators=(",", ":"), allow_nan=False)
    if args.verify:
        if json.loads(packed) != json.loads(OUT.read_bytes()):
            raise ValueError("Gauge finite evidence changed")
        print(
            "Verified observer detector slopes and both chart-lane comparisons through two refinements."
        )
    else:
        print(packed)
