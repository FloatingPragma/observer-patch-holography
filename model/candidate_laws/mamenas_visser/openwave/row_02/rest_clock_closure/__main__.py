"""Produce two stations' original-start integer ledgers for the spectrometer."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    MESH,
    loaded_source,
    mass,
    rest,
    source,
)
from .instrument import (
    BALANCED,
    SIGNS,
    coherent,
    corrected_turns,
    counts,
    native,
    terminal,
)

HERE = Path(__file__).resolve().parent
STORE = HERE.parents[1] / "row_03/weighed_return/passive_reference/time-balance.json"
SEEDS = (862301, 862303)
SHOTS = 2**22
WAITS = (0, 1, 8)
PORTS = tuple(mass.PORTS)
LEDGER = HERE / "counts.json.gz"


def digest(contents):
    return hashlib.sha256(contents).hexdigest()


def encode(obj):
    return (
        json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def acquire():
    excerpt, calibration, _, _ = loaded_source()
    reference = json.loads(STORE.read_bytes())
    labs = []
    for lab, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        standards = reference["labs"][lab]["optically_calibrated_standards"]
        sources = []
        for port in PORTS:
            u, unfiltered, modes, _, _ = source(excerpt, port, calibration["contrast"])
            frame = modes[:, [2, 0, 1]]  # physical terminal labels cold, axial, upper
            sector = int(rest.sphere.first_word(excerpt)[port])
            path, pulses, error = corrected_turns(port, sector)
            launch = np.kron(unfiltered, frame[:, 0])
            one_contact_native = sum(
                terminal(project @ launch, frame) for project in SIGNS
            )
            one_contact_coherent = terminal(BALANCED @ launch, frame)
            if not np.allclose(one_contact_native, one_contact_coherent, atol=2e-13):
                raise ArithmeticError("the single-contact calibration failed")
            item = {
                "port": port,
                "sector": sector,
                "edge": path,
                "inverse_error_bound": 1e-12,
                "single_native": counts(one_contact_native, rng, SHOTS),
                "single_coherent": counts(one_contact_coherent, rng, SHOTS),
                "settings": [],
            }
            if error > item["inverse_error_bound"]:
                raise ArithmeticError("inverse calibration failed")
            for standard in PORTS:
                low, high = standards[str(standard)]
                spacing = (low + high) / 2
                for wait in WAITS:
                    left = np.linalg.matrix_power(u, wait * MESH)
                    for cycle in range(4):
                        angle = wait * spacing * np.arange(
                            3
                        ) + cycle * math.pi / 2 * np.array([0, 1, 1])
                        right = frame @ np.diag(np.exp(-1j * angle)) @ frame.conj().T
                        between = np.kron(left, right)
                        item["settings"].append(
                            {
                                "standard": standard,
                                "wait": wait,
                                "phase_quarters": cycle,
                                "native": counts(
                                    native(launch, between, frame, pulses), rng, SHOTS
                                ),
                                "coherent": counts(
                                    coherent(launch, between, frame), rng, SHOTS
                                ),
                            }
                        )
            sources.append(item)
        labs.append(
            {
                "station": "AB"[lab],
                "seed": seed,
                "optical_intervals": standards,
                "sources": sources,
            }
        )
    return {
        "schema": 1,
        "shots_per_table": SHOTS,
        "word_per_radar_time": MESH,
        "waits": WAITS,
        "optical_calibration_sha256": digest(STORE.read_bytes()),
        "sphere_excerpt_sha256": digest(rest.sphere.EXCERPT.read_bytes()),
        "weak_posted_contrast": calibration["contrast"],
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="create the first receipt; refuses overwrite",
    )
    args = parser.parse_args()
    encoded = encode(acquire())
    if args.write:
        with LEDGER.open("xb") as target:
            target.write(gzip.compress(encoded, mtime=0))
    elif gzip.decompress(LEDGER.read_bytes()) != encoded:
        raise ValueError("ledger differs from full source replay")
    print(f"Original-start ledger {digest(encoded)}")


if __name__ == "__main__":
    main()
