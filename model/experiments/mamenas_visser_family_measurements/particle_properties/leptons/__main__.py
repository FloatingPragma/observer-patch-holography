"""Probe the selected charged cyclic outputs and neutral mixing sources before assigning names."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    pair_modes,
)
from model.experiments.mamenas_visser_family_measurements.charged_leptons.mass import (
    __main__ as charged,
)
from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import (
    __main__ as detector,
)
from model.experiments.mamenas_visser_family_measurements.neutrinos.__main__ import (
    tag_basis,
)

HERE = Path(__file__).parent
SEEDS = (542991, 542993)


def source_preparations():
    pulse = json.loads((charged.HERE / "results.json").read_bytes())["qutrit_pulse"][
        "uniform_geometry"
    ]
    contrast = np.sqrt(pulse["booked_squared_stock"])
    frame = charged.axes(charged.EDGE, contrast)
    characters = frame @ charged.FOURIER
    prepared = (
        mv.seam_kraus(charged.EDGE, contrast)[0][:3, :3] @ frame @ charged.WEIGHTS
    )
    intensities = abs(characters.conj().T @ prepared) ** 2
    sorted_slots = np.argsort(intensities)
    stocks = {}
    for k, j in zip(
        ("cyclic_light", "cyclic_middle", "cyclic_heavy"), sorted_slots, strict=True
    ):
        stocks[k] = characters[:, j]
    for j, k in enumerate(("neutral_A", "neutral_B", "neutral_C")):
        stocks[k] = tag_basis()[:, j]
    return stocks, intensities.tolist()


def local_read(v, rotations, menu, fraction, rng):
    # A common orthogonal-sector neighbour receives the actual product instrument.
    ref = np.array([1, 1, 0]) / np.sqrt(2)
    joint = np.kron(np.r_[v, np.zeros(3)], np.r_[np.zeros(3), ref])
    ks = mv.seam_kraus((0, 1), np.sqrt(2))
    full = mv.channel(mv.pair_kraus(ks), np.outer(joint, joint.conj()))
    _, target = mv.marginals(full)
    reference_turn = ks[1][3:, 3:]
    aligned = reference_turn.conj().T @ target[3:, 3:] @ reference_turn
    quadratures = [detector.read_amplitude(2 * aligned[1, 0], rng) for _ in (-1, 1)]
    q = detector.normalized(detector.charge_phase(quadratures), fraction)
    geom = rotations["perpendicular_commutator"]["canonical_vector"]
    X = detector.read_amplitude(np.vdot(v, geom @ v), rng)
    # Source-sector zero has the fundamental action in the expressly supplied colour frame.
    colour = {}
    for name, t in sorted(menu.items()):
        if name == "trace":
            continue
        U = block_diag(expm(-1j * np.pi / 2 * t.reshape(3, 3)), np.eye(3))
        k = np.r_[v, np.zeros(3)]
        cnt = detector.binary(1 - abs(np.vdot(k, U @ k)) ** 2, rng)
        colour[name] = {"changed": cnt, "rate": detector.interval(cnt)}
    arcs = []
    for edge in mv.LABELLING:
        if 0 not in edge:
            continue
        u = mv.seam_kraus(edge, np.sqrt(2))[0][:3, :3]
        cnt = detector.binary(1 - abs(np.vdot(v, u @ v)) ** 2, rng)
        arcs.append({"edge": edge, "changed": cnt, "rate": detector.interval(cnt)})
    return {
        "charge_pointer": quadratures,
        "charge_in_reference_units": q,
        "canonical_closed_spatial_loop": X,
        "supplied_first_sector_colour_pulses": colour,
        "archived_incident_current_leakage": arcs,
        "mean_weak_singlet_candidate_leakage": np.mean(
            [a["rate"] for a in arcs], axis=0
        ).tolist(),
    }


def run():
    stocks, intensities = source_preparations()
    controls = detector.spatial_controls(0, 0, detector.actions(), np.eye(3))
    menu = pair_modes()
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        cal = [
            detector.read_amplitude(detector.charge_pointer(1, p, np.eye(3)), rng)
            for p in (-1, 1)
        ]
        fraction = detector.charge_phase(cal)
        rows = {}
        for k, v in stocks.items():
            rows[k] = {
                name: local_read(w, controls, menu, fraction, rng)
                for name, w in (("prepared", v), ("conjugate", v.conj()))
            }
        labs.append({"seed": seed, "positive_reference": cal, "rows": rows})
    return {
        "schema": "oph.mv.lepton_family_properties.v1",
        "shots": detector.SHOTS,
        "familywise_confidence": 0.99,
        "source": "sector 0 cyclic Fourier outputs and calibrated neutral tag stocks, including their conjugate preparations",
        "cyclic_character_probabilities": intensities,
        "labs": labs,
        "source_files_sha256": {
            r: hashlib.sha256((HERE.parents[1] / r).read_bytes()).hexdigest()
            for r in ("charged_leptons/mass/results.json", "neutrinos/results.json")
        },
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    args = p.parse_args()
    f = HERE / "results.json"
    result = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.write:
        f.write_text(result)
    elif f.read_text() != result:
        raise SystemExit("Lepton family properties differ")
    else:
        print("Charged and neutral source response records reproduced.")


if __name__ == "__main__":
    main()
