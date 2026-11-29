"""Compile finite tables from the registered six-dimensional Kraus operators."""

import argparse
import json
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from .geometry import base, digest

SCALE = 1 << 53
EDGES = list(law.LABELLING)
INCIDENT = [[i for i, edge in enumerate(EDGES) if p in edge] for p in range(12)]
EXTERNAL_VISITS = 4


def bounds(p):
    return np.ceil(np.clip(p, 0, 1) * SCALE).astype("<u8")


def compile_tables(folder, sim):
    gen = law.generators(*law.port_vectors())
    turns = np.empty((12, 12, 2, 5, 3, 3), "<f8")
    for p in range(12):
        for q in range(12):
            unitary = law.seam_unitary(law.seam_terms(gen[p], gen[q]), np.sqrt(2))
            if np.max(np.abs(unitary.imag)) > 1e-14:
                raise ValueError(
                    "The real-polarization kernel needs the Q=0 registration"
                )
            for s in range(2):
                block = unitary.real[3 * s : 3 * s + 3, 3 * s : 3 * s + 3]
                for k in range(5):
                    turns[p, q, s, k] = np.linalg.matrix_power(block, k)
    states = np.empty((12, 2, 32, 3), "<f8")
    for p, incident in enumerate(INCIDENT):
        for sector in range(2):
            for mask in range(32):
                u = np.array([1.0, 0.0, 0.0])
                for bit, i in enumerate(incident):
                    if mask >> bit & 1:
                        a, b = EDGES[i]
                        u = turns[a, b, sector, 1] @ u
                states[p, sector, mask] = u
    if not np.allclose(np.linalg.norm(states, axis=-1), 1, atol=2e-14, rtol=0):
        raise ArithmeticError("Unit vector normalization")
    cut = np.empty((30, 2, 32, 32), "<u8")
    for i, (p, q) in enumerate(EDGES):
        for s in range(2):
            dot = states[p, s] @ states[q, s].T
            cut[i, s] = bounds((1 - dot**2) / 2)
    root, back = base(sim)
    with (folder / "tables.bin").open("xb") as f:
        for array in (
            np.stack((root, back), axis=-1).astype("u1"),
            np.array(EDGES, dtype="u1"),
            np.array(INCIDENT, dtype="u1"),
            states,
            cut,
            bounds(1 - states[:, :, :, 0] ** 2),
            turns,
        ):
            f.write(array.tobytes())
    cfg = dict(
        schema="oph.mamenas_visser.screen_formation.v1",
        shots_per_swap_bank=1,
        first_preparation="independent identical (|0,x>+|1,x>)/sqrt(2) at each labelled port, x=(1,0,0)",
        first_herald="a zero-contrast service on each of (0,1),(2,3),(4,5),(6,7),(8,9),(10,11), then a projective sector reading at each endpoint",
        primary_sweeps=[
            "all 30 internal seams in listed order, four visits to every external seam",
            "all 30 internal seams in reverse order, four visits to every external seam",
        ],
        primary_reader="two independent Bernoulli draws on locally re-prepared stocks at the same measured history; click orthogonal to x in the recorded sector",
        additional_preparations="the separate L0 and L2 eight-shot files include independent complex Haar-pure stocks and matched pinching controls",
        external_visits=EXTERNAL_VISITS,
        seed_rule="2026112900 + subdivision depth",
        rng="SplitMix64(seed XOR (512*cell+tag)), top 53 bits; see execute.cpp",
        internal_seams=EDGES,
        incident=INCIDENT,
        root_neighbor=root.tolist(),
        root_reciprocal_slot=back.tolist(),
        candidate_sha256=digest(Path(law.__file__)),
        tables_sha256=digest(folder / "tables.bin"),
        orientation="lower global port address first, including between cells",
        external_followups="one common local triplet frame for the two gateway labels",
        numerical_domain="pure real triplet on each heralded branch; 53-bit detector grid",
    )
    (folder / "protocol.json").write_text(json.dumps(cfg, indent=2) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--sim", type=Path, required=True)
    args = ap.parse_args()
    compile_tables(args.out, args.sim)
