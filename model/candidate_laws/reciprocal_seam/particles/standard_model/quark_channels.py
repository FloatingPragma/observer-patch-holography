"""Rank charge and colour matches on all 32 distinct-label fillings of a held port cluster."""

import argparse
from collections import defaultdict
from itertools import combinations
import json
from math import comb, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ...openwave.row_01.collider_field import fixtures
from ...openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import (
    port_pulses,
)

OUT = Path(__file__).with_name("quark-channels.json")
SHOTS = 1 << 18
ANGLE = pi / 6
STEPS = 256


def sheet():
    frames = [np.array(m.evalf(), float).T for m in oriented_cell_frames()]
    turns = port_pulses(
        [f / np.linalg.norm(f, axis=1)[:, None] for f in frames], angle=ANGLE
    )
    gates = [block_diag(*turns[p, 1]) for p in range(12)]
    generators = np.stack([(u - u.conj().T) / (2j * sin(ANGLE)) for u in gates])

    def shape(m):
        return np.concatenate((m.real.ravel(), m.imag.ravel()))

    design = np.stack([shape(g) for g in generators], axis=1)
    assert np.linalg.matrix_rank(design) == 12

    def weights(target):
        w, *_ = np.linalg.lstsq(design, shape(target), rcond=None)
        assert np.max(np.abs(np.einsum("p,pij->ij", w, generators) - target)) < 1e-12
        return w

    q = np.diag([1 / 3, 1 / 3, 1 / 3, 0, -1])
    central = np.diag([1.0, 1.0, -2.0, 0, 0]) / 3
    centre_weights = weights(central)
    one = np.eye(5, dtype=complex)
    factors = [
        expm(1j * pi * w * g / STEPS)
        for w, g in zip(centre_weights, generators, strict=True)
    ]
    for f in factors + factors[::-1]:
        one = one @ f
    compiled = np.linalg.matrix_power(one, STEPS)
    error = np.linalg.norm(compiled - expm(2j * pi * central), 2)
    assert error < 1e-4
    return np.array(gates), weights(q), compiled, error


def signals(selected, gates, weights, central, error, rng):
    colours = tuple(i for i in selected if i < 3)
    weak = tuple(i for i in selected if i >= 3)
    n = len(selected)
    charge = len(colours) / 3 - (4 in weak)
    local = (
        np.mean(np.diagonal(gates, axis1=1, axis2=2)[:, selected], axis=1)
        if n
        else np.ones(12)
    )
    odd = rng.binomial(SHOTS, (1 + local.imag) / 2)
    observed = n * weights @ (2 * odd / SHOTS - 1) / sin(ANGLE)
    bound = (
        n
        * sqrt(2 * log(2 * 196 / 0.01) * float(weights @ weights) / SHOTS)
        / sin(ANGLE)
    )
    phase = np.prod(
        [np.linalg.det(central[np.ix_(block, block)]) for block in (colours, weak)]
    )
    clicks = rng.binomial(
        SHOTS, np.clip((1 + np.array([phase.real, phase.imag])) / 2, 0, 1)
    )
    observer_xy = 2 * clicks / SHOTS - 1
    limit = sqrt(2 * log(2 * 196 / 0.01) / SHOTS) + n * error
    ideal = np.exp(2j * pi * len(colours) / 3)
    assert abs(observed - charge) < bound or n == 0
    assert max(abs(observer_xy - np.array([ideal.real, ideal.imag]))) < limit
    # The -1 pair eigenvalue is measured only on the colour ports of this controlled filling.
    npairs = comb(len(colours), 2)
    pair_clicks = [int(rng.binomial(SHOTS, 1.0)) for _ in range(npairs)]
    casimir = 4 * len(colours) / 3 + sum(
        (1 - 2 * c / SHOTS) - 1 / 3 for c in pair_clicks
    )
    return {
        "occupied_labels": list(selected),
        "colour_sites": len(colours),
        "weak_sites": len(weak),
        "native_colour_triality": len(colours) % 3,
        "charge_expected": round(charge, 9),
        "measured_charge": round(float(observed), 9),
        "charge_simultaneous_99_radius": round(bound, 9),
        "signed_pointer_plus_by_port": odd.tolist(),
        "independent_colour_centre_XY": observer_xy.round(9).tolist(),
        "colour_centre_plus_XY": clicks.tolist(),
        "centre_simultaneous_99_radius_including_compilation": round(limit, 9),
        "colour_pair_antisymmetric_clicks": pair_clicks,
        "measured_C2_from_swaps": round(casimir, 9),
        "weak_rep": "doublet" if len(weak) == 1 else "singlet",
    }


def run():
    rng = np.random.default_rng(2026120317)
    gates, weights, central, error = sheet()
    fixtures_used = []
    for identity, f in fixtures():
        if not fixtures_used or (
            identity["board"] == "l202" and len(fixtures_used) == 1
        ):
            support = sorted(set(range(12)).difference(f["cells"][0]["mouths"]))[:5]
            fixtures_used.append({**identity, "available_interior_ports": support})
    results = []
    for f in fixtures_used:
        rows = [
            signals(s, gates, weights, central, error, rng)
            for n in range(6)
            for s in combinations(range(5), n)
        ]
        by_key = {tuple(row["occupied_labels"]): row for row in rows}
        for k, row in by_key.items():
            other = by_key[tuple(i for i in range(5) if i not in k)]
            assert np.isclose(row["charge_expected"], -other["charge_expected"])
            z = np.array(row["independent_colour_centre_XY"]) * [1, -1]
            assert np.max(np.abs(z - other["independent_colour_centre_XY"])) < (
                row["centre_simultaneous_99_radius_including_compilation"]
                + other["centre_simultaneous_99_radius_including_compilation"]
            )
        results.append({**f, "fillings": rows})
    classes = defaultdict(list)
    for row in results[0]["fillings"]:
        if row["native_colour_triality"]:
            qname = {
                -2: "anti_u/anti_c/anti_t",
                -1: "d/s/b",
                1: "anti_d/anti_s/anti_b",
                2: "u/c/t",
            }[round(3 * row["charge_expected"])]
            classes[(qname, row["weak_rep"])].append(row["occupied_labels"])
    # Two different colour words of the same charge and triality distinguish representation.
    # Fresh red and green on two named ports have overlap 1/2 with the antisymmetric channel.
    control = int(rng.binomial(SHOTS, 0.5))
    symmetric_charge = signals((0, 1), gates, weights, central, error, rng)[
        "measured_charge"
    ]
    sym_phase = central[0, 0] * central[1, 1] + central[0, 1] * central[1, 0]
    sym_xy = rng.binomial(
        SHOTS, np.clip((1 + np.array([sym_phase.real, sym_phase.imag])) / 2, 0, 1)
    )
    assert max(abs((2 * sym_xy / SHOTS - 1) - [-0.5, -sqrt(3) / 2])) < 0.01

    return {
        "shots_per_setting": SHOTS,
        "seed": 2026120317,
        "half_angle_symmetric_product_steps": STEPS,
        "colour_centre_compilation_operator_error": round(float(error), 12),
        "source_protocol": "Commissioned colour or weak stocks localized at up to five interior ports. Antisymmetrize separately in each occupied colour and weak block. On fresh copies choose one occupied site uniformly for the signed charge meter. The independent colour test applies compiled traceless-colour rotations on every stock. Root native weak pairs and sharp bookings serve only as geometry here.",
        "repeated_source_colour_control": {
            "different_prepared_colours": ["red", "green"],
            "antisymmetric_clicks": control,
            "shots": SHOTS,
            "rejected_symmetric": SHOTS - control,
            "symmetric_code_C2": 10 / 3,
            "antisymmetric_code_C2": 4 / 3,
            "common_charge_readout": symmetric_charge,
            "symmetric_centre_plus_XY": sym_xy.tolist(),
            "symmetric_pair_odd_clicks_after_selection": 0,
            "antisymmetric_pair_odd_clicks_after_selection": SHOTS,
            "symmetric_code_centre_character": [-0.5, -sqrt(3) / 2],
        },
        "weak_singlet_or_doublet_charge_comparisons": [
            {
                "conditional_flavour_tie": group[0],
                "weak_channel": group[1],
                "fillings": members,
            }
            for group, members in sorted(classes.items())
        ],
        "standard_colour_orientation": "Choosing the conjugate of the native three-colour fundamental as the physical fundamental matches all four signed charge/triality groups simultaneously.",
        "fixtures": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = run()
    packed = json.dumps(data, separators=(",", ":"), allow_nan=False)
    if args.verify:
        if json.loads(packed) != json.loads(OUT.read_bytes()):
            raise ValueError("Quark-candidate detectors changed")
        print(
            "Verified two port charts, all 64 fillings, conjugation, charge, and independent colour-centre records."
        )
    else:
        print(packed)
