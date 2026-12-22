"""Additional acquisition with both true native turns in the original fixed frame."""

import argparse
import gzip
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    MESH,
    loaded_source,
    rest,
    source,
)
from .__main__ import HERE, PORTS, SHOTS, STORE, WAITS, digest, encode
from .instrument import counts, native

LEDGER = HERE / "bare-counts.json.gz"
SEEDS = (862307, 862311)


def acquire():
    excerpt, calibration, _, _ = loaded_source()
    reference = json.loads(STORE.read_bytes())
    labs = []
    for idx, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        standards = reference["labs"][idx]["optically_calibrated_standards"]
        sources = []
        for port in PORTS:
            u, unfiltered, modes, _, _ = source(excerpt, port, calibration["contrast"])
            frame = modes[:, [2, 0, 1]]
            sector = int(rest.sphere.first_word(excerpt)[port])
            block = slice(3 * sector, 3 * sector + 3)
            neighbor = min(
                b if a == port else a for a, b in law.LABELLING if port in (a, b)
            )
            launch = np.kron(unfiltered, frame[:, 0])
            item = {
                "port": port,
                "sector": sector,
                "neighbor": neighbor,
                "initial_donor": counts(
                    abs(frame.conj().T @ unfiltered) ** 2, rng, SHOTS
                ),
                "settings": [],
            }
            for reverse in (False, True):
                edge = (neighbor, port) if reverse else (port, neighbor)
                pulses = {False: np.eye(9)}
                spin = law.seam_kraus(edge, math.sqrt(2))[sector][block, block]
                pulses[True] = np.kron(spin, spin)
                for std in PORTS:
                    v = sum(standards[str(std)]) / 2
                    for wait in WAITS:
                        donor = np.linalg.matrix_power(u, wait * MESH)
                        for cycle in range(4):
                            angle = wait * v * np.arange(
                                3
                            ) + cycle * math.pi / 2 * np.array([0, 1, 1])
                            receiver = (frame * np.exp(-1j * angle)) @ frame.conj().T
                            between = np.kron(donor, receiver)
                            item["settings"].append(
                                {
                                    "reverse": reverse,
                                    "standard": std,
                                    "wait": wait,
                                    "phase_quarters": cycle,
                                    "native": counts(
                                        native(launch, between, frame, pulses),
                                        rng,
                                        SHOTS,
                                    ),
                                }
                            )
            sources.append(item)
        labs.append(
            {
                "station": "AB"[idx],
                "seed": seed,
                "optical_intervals": standards,
                "sources": sources,
            }
        )
    return {
        "schema": 1,
        "shots_per_table": SHOTS,
        "sphere_excerpt_sha256": digest(rest.sphere.EXCERPT.read_bytes()),
        "optical_calibration_sha256": digest(STORE.read_bytes()),
        "labs": labs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="record once")
    args = parser.parse_args()
    raw = encode(acquire())
    if args.write:
        with LEDGER.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(LEDGER.read_bytes()) != raw:
        raise ValueError("bare-contact replay differs")
    print(f"Bare-contact original-start ledger {digest(raw)}")
