"""Measure a frozen polarization revival on unselected held sphere addresses."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import reader
from model.experiments.mamenas_visser_family_measurements.neutrinos.__main__ import (
    tag_basis,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import (
    material,
)

HERE = Path(__file__).resolve().parent
LEVELS = (12, 13)
CUTS = (1, 11, 12, 13)
SEEDS = (805312, 805313)
SHOTS = 2**21
RADIUS = float(np.sqrt(np.log(2 * 32768 / 0.01) / (2 * SHOTS)))


def addresses(level, root):
    width = 4**level
    seen = set()
    for slot in range(4):
        label = f"mv-twelve-word-holdout-v1/{level}/{root}/{slot}"
        offset = int.from_bytes(sha256(label.encode()).digest(), "big") % width
        while offset in seen or root * width + offset == 0:
            offset = (offset + 1) % width
        seen.add(offset)
        yield root * width + offset


def capture(archive):
    raw_cfg = (archive / "protocol.json").read_bytes()
    cfg = json.loads(raw_cfg)
    stock = []
    for level in LEVELS:
        for root in range(20):
            for address in addresses(level, root):
                rows = {
                    name: reader.row(archive, level, address, name, n).hex()
                    for name, n in sphere.FILES.items()
                }
                peers = []
                for slot, gateway in enumerate(bytes.fromhex(rows["gates"])):
                    peer, back = reader.peer(cfg, level, address, slot)
                    peers.append(
                        {
                            "port": gateway & 15,
                            "peer_port": gateway >> 4,
                            "peer_cell": peer,
                            "peer_slot": back,
                        }
                    )
                stock.append(
                    {
                        "level": level,
                        "cell": address,
                        "root": root,
                        "peers": peers,
                        "cell_bytes_hex": rows,
                    }
                )
    return {
        "selection": "mv-twelve-word-holdout-v1",
        "protocol_sha256": sha256(raw_cfg).hexdigest(),
        "cells": stock,
    }


def decision(counts):
    """Use only recorded correct/incorrect counts, at both stations."""
    f = counts / SHOTS
    lower, upper = f - RADIUS, f + RADIUS
    other = [0, 1, 3]
    returned = (lower[:, 2] > 0.99).all()
    resolved_departures = (upper[:, other].min(axis=2) < 0.95).all()
    excluded = (upper[:, 2] <= 0.99).any() or (
        lower[:, other].min(axis=2) >= 0.95
    ).any()
    result = (
        "confirmed"
        if returned and resolved_departures
        else "excluded"
        if excluded
        else "inconclusive"
    )
    return result, bool((lower[:, 2].sum(axis=1) > 4 / 3).all()), bool(returned)


def run(stock):
    banks = [np.random.default_rng(seed) for seed in SEEDS]
    z = tag_basis()
    fourier = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
    frames = (z, z @ fourier)
    sample = []
    totals = {}
    for entry in stock["cells"]:
        level = str(entry["level"])
        tape = sphere.steps(entry)
        cases = []
        for port, sector in enumerate(sphere.first_word(entry)):
            service, fired = material(tape, port, sector, np.sqrt(2.0))
            p = np.array(
                [
                    [
                        np.mean(
                            abs(
                                np.diag(
                                    u.conj().T @ np.linalg.matrix_power(service, n) @ u
                                )
                            )
                            ** 2
                        )
                        for u in frames
                    ]
                    for n in CUTS
                ]
            )
            if np.min(p) < -1e-12 or np.max(p) > 1 + 1e-12:
                raise ArithmeticError("invalid tag-match probability")
            readings = np.array(
                [rng.binomial(SHOTS, np.clip(p, 0, 1).round(12)) for rng in banks]
            )
            result, coherent, returned = decision(readings)
            process_bound = readings[:, 2].sum(axis=1) / SHOTS - 2 * RADIUS - 1
            cases.append(
                {
                    "port": port,
                    "sector": sector,
                    "fired": len(fired),
                    "correct_by_lab_cut_basis": readings.tolist(),
                    "distinctive": result,
                    "coherence_witness": coherent,
                    "resolved_return": returned,
                    "identity_process_fidelity_lower_by_lab": np.maximum(
                        process_bound, 0
                    ).tolist(),
                }
            )
            for group in ("all", f"sector_{sector}", "active" if fired else "idle"):
                row = totals.setdefault(level, {}).setdefault(group, Counter())
                row["tested"] += 1
                row[result] += 1
                row["coherent"] += int(coherent)
                row["resolved_return"] += int(returned)
        sample.append(
            {
                "level": entry["level"],
                "root": entry["root"],
                "cell": entry["cell"],
                "ports": cases,
            }
        )
    faces = {
        str(level): sorted(
            {
                row["root"]
                for row in sample
                if row["level"] == level
                and any(p["distinctive"] == "confirmed" for p in row["ports"])
            }
        )
        for level in LEVELS
    }
    return {
        "levels": list(LEVELS),
        "exposures": list(CUTS),
        "shots_per_match_detector": SHOTS,
        "simultaneous_radius": RADIUS,
        "banks": list(SEEDS),
        "source_protocol_sha256": stock["protocol_sha256"],
        "counts": totals,
        "root_faces_with_distinctive_returns": faces,
        "records": sample,
    }


def write(path, data):
    path.write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive",
        type=Path,
        help="extract the fixed USB addresses or check against them",
    )
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    src, out = HERE / "bookings.json", HERE / "results.json"
    if args.archive is None:
        stock = json.loads(src.read_bytes())
    else:
        stock = capture(args.archive)
        if args.check:
            if stock != json.loads(src.read_bytes()):
                raise SystemExit("Held archive slice differs from its recorded sphere.")
        else:
            write(src, stock)
    result = run(stock)
    if args.check:
        if result != json.loads(out.read_bytes()):
            raise SystemExit("Held sphere detector counts differ.")
        print("All 1,920 ports and both stations reproduced their readings.")
    else:
        write(out, result)
        print(json.dumps(result["counts"], indent=2))


if __name__ == "__main__":
    main()
