"""Read charged-current partners of held exterior fillings under each single port pulse."""

import argparse
import json
from math import log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ...openwave.row_01.collider_field import fixtures
from ...openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import (
    port_pulses,
)

OUT = Path(__file__).with_name("weak-partners.json")
SHOTS = 1 << 16
OCCUPATIONS = [tuple(j for j in range(5) if mask & (1 << j)) for mask in range(32)]
THREE_Q = np.array(
    [len([j for j in occ if j < 3]) - 3 * (4 in occ) for occ in OCCUPATIONS]
)


def exterior_gate(u):
    amplitude = np.zeros((32, 32), complex)
    for i, out in enumerate(OCCUPATIONS):
        for j, prep in enumerate(OCCUPATIONS):
            if len(out) == len(prep):
                amplitude[i, j] = np.linalg.det(u[np.ix_(out, prep)])
    assert np.linalg.norm(amplitude.conj().T @ amplitude - np.eye(32)) < 1e-12
    return amplitude


def measure():
    frames = [np.array(m.evalf(), float).T for m in oriented_cell_frames()]
    frames = [f / np.linalg.norm(f, axis=1)[:, None] for f in frames]
    angle = pi / 6
    pulses = port_pulses(frames, angle)
    kernels = []
    max_error = 0.0
    allowed = set()
    for port in range(12):
        plus = exterior_gate(block_diag(*pulses[port, 1]))
        inverse = exterior_gate(block_diag(*pulses[port, -1]))
        assert np.linalg.norm(inverse @ plus - np.eye(32)) < 1e-12
        kernel = np.abs(plus) ** 2
        predicted_flip = sin(angle / 2) ** 2 * (1 - frames[1][port, 2] ** 2)
        for j, prep in enumerate(OCCUPATIONS):
            colours = sum(k < 3 for k in prep)
            weak = sum(k >= 3 for k in prep)
            direction = 1 if 4 in prep else -1
            changed = THREE_Q != THREE_Q[j]
            expected = predicted_flip if weak == 1 else 0.0
            max_error = max(max_error, abs(kernel[changed, j].sum() - expected))
            for i in np.flatnonzero(kernel[:, j] > 1e-13):
                assert sum(k < 3 for k in OCCUPATIONS[i]) == colours
                if THREE_Q[i] != THREE_Q[j]:
                    assert weak == 1 and THREE_Q[i] - THREE_Q[j] == 3 * direction
                    allowed.add(
                        (
                            colours,
                            int(min(THREE_Q[i], THREE_Q[j])),
                            int(max(THREE_Q[i], THREE_Q[j])),
                        )
                    )
        kernels.append(kernel)
    assert max_error < 1e-13 and len(allowed) == 4

    # Two independently sampled panels share the calibrated single-cell analyser.
    selected = {}
    for identity, fixture in fixtures():
        selected.setdefault(identity["board"], (identity, fixture))
    bound = sqrt(log(2 * 32 * 12 * len(selected) / 0.01) / (2 * SHOTS))
    rng = np.random.default_rng(12032026)
    panels = []
    for identity, fixture in selected.values():
        counts = []
        single_hits = dark_hits = 0
        for j, prep in enumerate(OCCUPATIONS):
            single = sum(k >= 3 for k in prep) == 1
            delta = THREE_Q != THREE_Q[j]
            row = []
            for kernel in kernels:
                p = kernel[:, j] / kernel[:, j].sum()
                observed = rng.multinomial(SHOTS, p)
                hits = int(observed[delta].sum())
                assert abs(hits / SHOTS - p[delta].sum()) < bound
                row.append(hits)
            counts.append(row)
            if single:
                single_hits += sum(row)
            else:
                dark_hits += sum(row)
        assert dark_hits == 0 and single_hits > 0
        panels.append(
            {
                **identity,
                "preparation_interior_ports": sorted(
                    set(range(12)) - set(fixture["cells"][0]["mouths"])
                )[:5],
                "charge_change_counts_by_mask_and_port": counts,
                "weak_doublet_clicks": single_hits,
                "weak_singlet_clicks": dark_hits,
                "shots_per_panel_per_weak_sector": 16 * 12 * SHOTS,
            }
        )
    return {
        "shots_per_setting": SHOTS,
        "panels": panels,
        "charge_pairs_in_units_e_over_3_by_colour_occupancy": sorted(allowed),
        "max_abs_difference_from_one_stock_formula": round(max_error, 14),
        "per_setting_simultaneous_99_absolute_error_bound": round(bound, 8),
        "mean_analytic_doublet_flip_probability": round(
            2 * sin(angle / 2) ** 2 / 3, 10
        ),
        "protocol": "Commissioned held exterior fillings and before/after charge readout at registered source geometries. Each probe is one existing fixed port turn. No release, propagating W pole, spacetime chirality or flavour vertex is assumed.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.loads(json.dumps(measure()))
    if args.verify:
        if json.loads(OUT.read_bytes()) != result:
            raise ValueError("Weak partner observations changed")
        print(
            "Verified four signed doublet pairs and the singlet controls on 768 settings."
        )
    else:
        print(json.dumps(result, indent=2))
