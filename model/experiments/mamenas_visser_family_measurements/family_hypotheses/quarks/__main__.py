"""Measure a rephasing-invariant quartet in actual booked three-colour words."""

import argparse
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.assignments.colour_matter import (
    __main__ as archive,
)
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    current,
)


HERE = Path(__file__).resolve().parent
SEED = 2793415
SHOTS = 2**25
RADIUS = float(np.sqrt(2 * np.log(2 * 8192 / 0.01) / SHOTS))
QUARTETS = (((0, 1), (0, 1)), ((0, 2), (1, 2)))
FOURIER = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
ARMS = (
    "registered",
    "quadrupole",
    "conjugate current",
    "reverse registered",
    "reverse quadrupole",
    "rephased quadrupole",
    "Fourier readout on registered",
)


@cache
def turn(edge, sector, setting):
    b = slice(3 * sector, 3 * sector + 3)
    if setting == "registered":
        return law.seam_kraus(edge, np.sqrt(2))[sector][b, b]
    a, c = edge
    gens = current("full")
    if setting == "conjugate current":
        # Q is real symmetric. This constructs a new generator before exponentiation.
        gens = law.generators(*law.port_vectors(), charges=-gens[:, :3, :3].imag)
    unit = law.seam_unitary(law.seam_terms(gens[a], gens[c]), np.sqrt(2))
    return law.kraus(unit)[sector][b, b]


def routes(rows):
    for cell in sorted(map(int, rows)):
        data = bytes.fromhex(rows[str(cell)]["internal"])
        sectors = int.from_bytes(data[:2], "little")
        negative = int.from_bytes(data[2:6], "little")
        for port in range(12):
            order = tuple(
                edge
                for j, edge in enumerate(law.LABELLING)
                if port in edge and negative >> j & 1
            )
            yield cell, port, (sectors >> port) & 1, order


def transport(edges, sector, setting):
    unit = np.eye(3, dtype=complex)
    for edge in edges:
        unit = turn(edge, sector, setting) @ unit
    return unit


def amps(unit, quartet):
    (i, k), (j, last_in) = quartet
    return unit[i, j] * unit[k, last_in], unit[i, last_in] * unit[k, j]


def quartet_meter(unit, quartet, path_phase, rng):
    a, b = amps(unit, quartet)
    coherence = a * b.conjugate() * path_phase
    accepted = (abs(a) ** 2 + abs(b) ** 2) / 2
    counts = []
    signed = []
    for component in (coherence.real, coherence.imag):
        probs = np.array(
            [(accepted + component) / 2, (accepted - component) / 2, 1 - accepted]
        )
        if probs.min() < -1e-12:
            raise ArithmeticError("Invalid joint event")
        probs = np.maximum(0, np.round(probs, 14))
        x = rng.multinomial(SHOTS, probs / probs.sum())
        counts.append(x.tolist())
        signed.append((int(x[0]) - int(x[1])) / SHOTS)
    z = complex(*signed) * path_phase.conjugate()
    return {
        "pointer_plus_minus_refused_XY": counts,
        "real": z.real,
        "imaginary": z.imag,
        "imaginary_interval": [z.imag - RADIUS, z.imag + RADIUS],
    }


def panel(unit, path_phase, rng):
    intensities = [
        int(rng.binomial(SHOTS, min(1.0, abs(unit[i, j]) ** 2)))
        for i, j in ((0, 1), (1, 0))
    ]
    difference = (intensities[0] - intensities[1]) / SHOTS
    return {
        "primary": quartet_meter(unit, QUARTETS[0], path_phase, rng),
        "other_colours": quartet_meter(unit, QUARTETS[1], path_phase, rng),
        "one_copy_transfers_01_10": intensities,
        "one_copy_difference": difference,
        "one_copy_difference_interval": [difference - RADIUS, difference + RADIUS],
    }


def phase_set(rng):
    v = rng.uniform(-np.pi, np.pi, size=(2, 3))
    return v, [np.diag(np.exp(1j * r)) for r in v]


def classify(lohi):
    return int(lohi[0] > 0) - int(lohi[1] < 0)


def summary(records):
    stats = {}
    for partition in ("root", "held"):
        rows = [x for x in records if (x["cell"] == 0) == (partition == "root")]
        for arm in ARMS:
            for sector in (0, 1):
                subset = [r for r in rows if r["sector"] == sector]
                reports = [[lab["arms"][arm] for lab in row["labs"]] for row in subset]
                signs = [
                    [classify(b["primary"]["imaginary_interval"]) for b in pair]
                    for pair in reports
                ]
                ints = [
                    b["primary"]["imaginary_interval"] for pair in reports for b in pair
                ]
                stats[f"{partition}/{arm}/{sector}"] = {
                    "words": len(subset),
                    "resolved_each": [sum(s[k] != 0 for s in signs) for k in (0, 1)],
                    "same_resolved_sign": sum(
                        s[0] != 0 and s[0] == s[1] for s in signs
                    ),
                    "max_absolute_upper": max(
                        (max(abs(a), abs(b)) for a, b in ints), default=0.0
                    ),
                }
    return stats


def run():
    excerpt = json.loads((archive.HERE / "results.json").read_bytes())["source_excerpt"]
    rows = excerpt["rows_hex"]
    rngs = [np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(2)]
    records = []
    for cell, port, b, edges in routes(rows):
        n = transport(edges, b, "registered")
        q = transport(edges, b, "quadrupole")
        m = transport(edges, b, "conjugate current")
        rev = {s: transport(edges[::-1], b, s) for s in ("registered", "quadrupole")}
        item = {
            "cell": cell,
            "port": port,
            "sector": b,
            "active_edges": edges,
            "labs": [],
        }
        for k, rng in enumerate(rngs):
            path_phase = (1, 1j)[k]
            angles, phases = phase_set(rng)
            values = (
                n,
                q,
                m,
                rev["registered"],
                rev["quadrupole"],
                phases[0] @ q @ phases[1],
                FOURIER @ n,
            )
            item["labs"].append(
                {
                    "endpoint_phase_angles": angles.tolist(),
                    "arms": {
                        s: panel(u, path_phase, rng)
                        for s, u in zip(ARMS, values, strict=True)
                    },
                }
            )
        records.append(item)
    blank = [
        {
            s: panel(u, (1, 1j)[k], rng)
            for s, u in [("plain", np.eye(3)), ("Fourier only", FOURIER)]
        }
        for k, rng in enumerate(rngs)
    ]
    return {
        "schema": "oph.mv.colour_word_quartet.v1",
        "seed": SEED,
        "shots_per_setting": SHOTS,
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "source_rows_hex": rows,
        "confidence_family": 0.99,
        "signed_radius": RADIUS,
        "quartets": QUARTETS,
        "blank": blank,
        "summary": summary(records),
        "words": records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.check:
        if raw != path.read_text():
            raise SystemExit("Word records differ")
        print("Colour quartet records reproduced.")
    else:
        path.write_text(raw)


if __name__ == "__main__":
    main()
