"""Acquire two independent development ledgers for the path and conversion instruments."""

import argparse
import gzip
import json
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

from .instrument import (
    BIAS,
    HISTORIES,
    MESH,
    OSC,
    WAIT,
    extract,
    histogram,
    outcomes,
    source_checks,
)

HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (267911, 267913)
STANDARD = HERE.parents[1] / "row_03/weighed_return/passive_reference/time-balance.json"


def encoded(x):
    return (
        json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def acquire():
    source_hash, contrast, src = extract()
    calibrations = json.loads(STANDARD.read_bytes())["labs"]
    starts = 0
    labs = []
    for i, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        tables = {}
        sources = {}
        for p, data in src.items():
            b, offers, u1, u0, occupied, blank = data
            _, moved = source_checks(p, b, occupied, blank)
            # Detector categories: all blank and optical photon, resident mark at
            # A, transported mark at B, unresolved. Native sum-N excludes the first.
            native = rng.multinomial(SHOTS, [0.0, 1 - moved, moved, 0.0]).tolist()
            # Explicit balanced converter, resolved before any dwell, same raw source.
            conversion = rng.multinomial(SHOTS, [0.5, 0.5, 0.0, 0.0]).tolist()
            starts += 2 * SHOTS
            sources[str(p)] = {
                "blank": b,
                "incident_pointer_copies_per_word": offers,
                "moved_native_and_converter_control": [native, conversion],
                "independent_transition": calibrations[i][
                    "optically_calibrated_standards"
                ][str(p)],
                "occupied": occupied.tolist(),
                "blank_vector": blank.tolist(),
                "left_turn_on_occupied": u1.tolist(),
                "left_turn_on_blank": u0.tolist(),
            }
            for system, pointers, history, k in product(
                ("pair", "single"), ("sharp", "mixed", "erased"), HISTORIES, WAIT
            ):
                rows = outcomes(system, pointers, k, history, data)
                tables["/".join(map(str, [p, system, pointers, history, k]))] = [
                    histogram(rows, q, rng, SHOTS) for q in ("x", "y")
                ]
                starts += 2 * SHOTS
        oscillator = {}
        for elapsed in (0.0, 1.0):
            osc = np.exp(-1j * OSC * elapsed)
            oscillator[str(int(elapsed))] = [
                rng.multinomial(SHOTS, [(1 + v) / 2, (1 - v) / 2]).tolist()
                for v in (osc.real, osc.imag)
            ]
            starts += 2 * SHOTS
        labs.append(
            {
                "seed": seed,
                "sources": sources,
                "oscillator": oscillator,
                "panels": tables,
            }
        )
    return {
        "schema": "mv.electron.rest-reference.1",
        "shots": SHOTS,
        "mesh": MESH,
        "word_waits": WAIT,
        "eraser_bias": BIAS,
        "oscillator_rate": OSC,
        "sphere_excerpt": source_hash,
        "source_contrast": contrast,
        "reference_sha256": sha256(STANDARD.read_bytes()).hexdigest(),
        "original_starts": starts,
        "labs": labs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = encoded(acquire())
    path = HERE / "counts.json.gz"
    if args.write:
        with path.open("xb") as dest:
            dest.write(gzip.compress(record, mtime=0))
    elif gzip.decompress(path.read_bytes()) != record:
        raise ValueError("development acquisitions changed")
    print("Original-start ledger", sha256(record).hexdigest())
