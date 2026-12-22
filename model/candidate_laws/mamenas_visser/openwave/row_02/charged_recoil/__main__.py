"""Acquire full launch, cyclic recoil and material flight records."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import (
    measure as original,
)
from .headline import analyze, serial


HERE = Path(__file__).resolve().parent
FORMATION = "417096da06d82981ba0088e27aa6ad47a8eddbd3fb2ce178bcd9ae26d21053aa"
SEEDS = (781031, 781039)
SHOTS = 2**21
AGES = (0, 1, 2, 4, 8)
R = np.arange(5)
FOURIER = np.exp(2j * np.pi * np.outer(R, R) / 5) / math.sqrt(5)


def cycle(seams, start):
    near = [{b if a == j else a for a, b in seams if j in (a, b)} for j in range(12)]
    pole = min(near[start])
    ring = [start, min(near[start] & near[pole])]
    while len(ring) < 5:
        options = (near[ring[-1]] & near[pole]) - set(ring)
        assert len(options) == 1
        ring.append(options.pop())
    assert ring[0] in near[ring[-1]]
    return pole, ring


def cleaned(p):
    p = np.asarray(p, dtype=float).ravel()
    if p.min() < -2e-12 or abs(p.sum() - 1) > 2e-10:
        raise ArithmeticError("Incomplete original-start outcome law")
    p = p.clip(0)
    return p / p.sum()


def bank(rngs, p):
    return [rng.multinomial(SHOTS, cleaned(p)).tolist() for rng in rngs]


def orbital_product(stocks):
    out = stocks[0]
    for s in stocks[1:]:
        out = np.kron(out, s)
    return out


def sign_readings(orbit, wave):
    material = (wave @ orbit).reshape([6] * 5)
    rows = []
    mask = np.indices([6] * 5) >= 3
    for e in range(5):
        swapped = material.swapaxes(e, (e + 1) % 5)
        edge = []
        for sign in (1, -1):
            probabilities = np.abs((material + sign * swapped) / 2) ** 2
            edge.append([probabilities[m].sum() / 5 for m in mask])
        rows.append(edge)
    return np.asarray(rows)


def acquire():
    formation = (original.HERE / "formation.json.gz").read_bytes()
    assert hashlib.sha256(formation).hexdigest() == FORMATION
    archive = json.loads(gzip.decompress(formation))
    seams = list(law.LABELLING)
    rngs = [np.random.default_rng(s) for s in SEEDS]
    energy = (1 - np.cos(2 * np.pi * R / 5)) / 2
    mix = np.eye(5) * 0.8
    for j in R:
        mix[j, (j + 1) % 5] = mix[j, (j - 1) % 5] = 0.1
    aperture = FOURIER[:, :2] @ FOURIER[:, :2].conj().T
    admitted = aperture[:, 0]
    accept = float(np.vdot(admitted, admitted).real)
    source = admitted / np.sqrt(accept)
    panels = {}
    for level, region in archive["levels"].items():
        for cell in region["cells"]:
            word = original.clock.rest.sphere.first_word(cell)
            if sum(word) != 1:
                continue
            port = word.index(1)
            pole, ring = cycle(seams, port)
            for j, a in enumerate(ring):
                edge = tuple(sorted((a, ring[(j + 1) % 5])))
                for contrast in law.CONTRAST_RANGE:
                    for k in law.seam_kraus(edge, contrast):
                        assert (
                            np.max(np.abs(k[:3, 3:])) < 2e-13
                            and np.max(np.abs(k[3:, :3])) < 2e-13
                        )
            tape = original.clock.rest.sphere.steps(cell)
            stocks = []
            for site in ring:
                s = word[site]
                full, _ = original.clock.rest.material(tape, site, s, math.sqrt(2))
                stock = np.zeros(6, complex)
                stock[3 * s : 3 * s + 3] = full[:, 0]
                stocks.append(stock)
            orbit = np.array(
                [orbital_product(stocks[-j:] + stocks[:-j]) for j in range(5)]
            )
            np.testing.assert_allclose(orbit @ orbit.conj().T, np.eye(5), atol=3e-13)
            reading = {}
            for pulse in (0, 1):
                interaction = np.ones((5, 5))
                if pulse:
                    np.fill_diagonal(interaction, -1.0)
                # Project the actually recoiling probe into each momentum bin.
                instrument = (interaction / math.sqrt(5)) @ FOURIER.conj()
                joint = source[:, None] * instrument
                born = {"momentum": np.abs(FOURIER.conj().T @ joint).T ** 2}
                native_sign = []
                for pointer, wave in enumerate(joint.T):
                    native_sign.append(sign_readings(orbit, wave))
                born["first_sign"] = np.asarray(native_sign)
                for t in AGES:
                    born[f"native/{t}"] = (
                        np.linalg.matrix_power(mix, t) @ (abs(joint) ** 2)
                    ).T
                    comparison = (FOURIER * np.exp(-1j * energy * t)) @ FOURIER.conj().T
                    born[f"reference/{t}"] = np.abs(comparison @ joint).T ** 2
                for name, probabilities in born.items():
                    p = np.r_[1 - accept, accept * probabilities.ravel()]
                    reading[f"{pulse}/{name}"] = bank(rngs, p)
            # All five matter ports are clear, including the replaced donor.
            # This probe-only calibration has no source aperture and one input.
            blank = bank(rngs, np.abs(FOURIER.conj().T @ FOURIER[:, 0]) ** 2)
            key = f"{level}/{cell['cell']}/{port}"
            panels[key] = {
                "cell": cell,
                "ring": ring,
                "pole": pole,
                "readings": reading,
                "blank": blank,
            }
    return {
        "formation_sha256": FORMATION,
        "seams": seams,
        "vectors": [x.tolist() for x in law.port_vectors()],
        "ages": list(AGES),
        "seeds": list(SEEDS),
        "starts": SHOTS,
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire()
    raw = serial(data)
    result = analyze(data)
    if args.write:
        (HERE / "counts.json.gz").write_bytes(gzip.compress(raw, mtime=0))
        (HERE / "results.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    else:
        if raw != gzip.decompress((HERE / "counts.json.gz").read_bytes()):
            raise ValueError("Original-start acquisition changed")
        if result != json.loads((HERE / "results.json").read_bytes()):
            raise ValueError("Reconstruction changed")
    print(result["summary"])


if __name__ == "__main__":
    main()
