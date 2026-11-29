"""Acquire all starts, independent native path comparisons and charged flux controls."""
import argparse
from functools import cache
import gzip
from itertools import combinations, pairwise
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_01.__main__ import cell_geometry
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import measure as sphere
from .headline import decode


HERE = Path(__file__).resolve().parent
SEEDS = (910481, 910482)
ROUTE_STARTS = 2**40
FLUX_STARTS = 2**19
CHARGES = (0, 0.5, 1, -1, 2)
WIRES = ("primary", "rechart", "reversed_flux")
MODES = ("sharp", "delayed")


def archived_stocks():
    archive = json.loads(gzip.decompress((sphere.HERE / "formation.json.gz").read_bytes()))
    cell = next(item for item in archive["levels"]["12"]["cells"] if item["cell"] == 4029)
    rest = sphere.clock.rest
    sectors = list(map(int, rest.sphere.first_word(cell)))
    assert sectors == [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    tape = rest.sphere.steps(cell)
    def first_column(port):
        frame, _ = rest.material(tape, port, sectors[port], math.sqrt(2.0))
        return frame[:, 0].real
    return first_column(3), first_column(2)


def source():
    vector, _ = archived_stocks()
    _, faces = cell_geometry()
    enrolled = []
    for face in faces:
        if 3 in face:
            face = list(map(int, face))
            start = face.index(3)
            enrolled.append(tuple(face[start:] + face[:start]))
    return vector, sorted(enrolled)


@cache
def rotation(edge):
    material = law.seam_kraus(edge, math.sqrt(2.0))[1][3:, 3:]
    np.testing.assert_allclose(material.imag, 0, atol=1e-14)
    result = material.real
    np.testing.assert_allclose(result.T @ result, np.eye(3), atol=1e-13)
    np.testing.assert_allclose(np.linalg.det(result), 1.0, atol=1e-13)
    return result


def evolve(vector, edges):
    for edge in edges:
        vector = rotation(edge) @ vector
    return vector


def route_menu(faces):
    neighbors = sorted(set(face[1] for face in faces) | set(face[2] for face in faces))
    for neighbor in neighbors:
        yield f"backtrack/{neighbor}", [(3, neighbor), (neighbor, 3)], []
    for i, j in combinations(range(len(faces)), 2):
        first = list(pairwise((*faces[i], 3)))
        second = list(pairwise((*faces[j], 3)))
        yield f"exchange/{i}-{j}", first + second, second + first
        yield f"same/{i}-{j}", first + second, first + second


def route_counts(rng, v, left, right):
    runners = ROUTE_STARTS
    failures = []
    for _ in (*left, *right):
        # Either SWAP sign, followed by either endpoint, has probability 1/4
        # on a mixed-sector pair, including the move that continues the run.
        negative_stay, positive_move, positive_stay, runners = map(
            int, rng.multinomial(runners, [0.25] * 4)
        )
        failures.append([negative_stay, positive_move, positive_stay])
    first, second = evolve(v, left), evolve(v, right)
    visibility = float(np.dot(first, second))**2
    p = np.clip((1-visibility)/2, 0, 0.5)
    if left == right:
        np.testing.assert_allclose(p, 0, atol=1e-13)
        p = 0.0
    negative = int(rng.binomial(runners, p))
    return [failures, runners-negative, negative]


def links(k, wire):
    flux = k * math.pi/4
    if wire == "rechart":
        chi = (0.4, -0.91, 1.23, 0.4)
        return [a + after - before for a, (before, after) in
                zip([flux, 0.0, 0.0], pairwise(chi), strict=True)]
    return [flux if wire == "primary" else -flux, 0.0, 0.0]


def flux_probabilities(q, angles, sharp):
    rho = np.diag([1.0, 0.0, 0.0]).astype(complex)
    records = []
    for (a, b), angle in zip(((0, 1), (1, 2), (2, 0)), angles, strict=True):
        swap = np.eye(3, dtype=complex)
        swap[a, a] = swap[b, b] = 0
        swap[b, a] = np.exp(1j*q*angle)
        swap[a, b] = swap[b, a].conjugate()
        plus = (np.eye(3) + swap) / 2
        out = plus @ rho @ plus
        records.append((rho.trace()-out.trace()).real)
        rho = np.diag(out.diagonal()) if sharp else out
    return np.maximum(0, np.array([*records, *rho.diagonal().real]))


def rail_probabilities(angles):
    phase = math.prod(np.exp(1j * angle) for angle in angles)
    return [np.clip((1+value)/2, 0, 1) for value in (phase.real, phase.imag)]


def measure():
    v, faces = source()
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        native = {name: route_counts(rng, v, l, r) for name, l, r in route_menu(faces)}
        rail, matter = {}, {}
        for wire in WIRES:
            for k in range(17):
                settings = links(k, wire)
                key = f"{wire}/{k}"
                rail[key] = [int(rng.binomial(FLUX_STARTS, p)) for p in rail_probabilities(settings)]
                for q in CHARGES:
                    for mode in MODES:
                        p = flux_probabilities(q, settings, mode == "sharp")
                        np.testing.assert_allclose(p.sum(), 1, atol=1e-13)
                        matter[f"{key}/{q}/{mode}"] = rng.multinomial(FLUX_STARTS, p/p.sum()).tolist()
        labs.append({"lab_seed": seed, "native": native, "rail": rail, "matter": matter})
    return {"source": [12,4029,3], "faces": faces, "route_starts": ROUTE_STARTS,
            "flux_starts": FLUX_STARTS, "labs": labs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate public counts and results")
    args = parser.parse_args()
    raw = sphere.encoded(measure())
    result = json.dumps(decode(json.loads(raw)), indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.write:
        (HERE / "counts.json.gz").write_bytes(gzip.compress(raw, mtime=0))
        (HERE / "results.json").write_text(result)
    else:
        assert gzip.decompress((HERE / "counts.json.gz").read_bytes()) == raw
        assert (HERE / "results.json").read_text() == result
        print("Both independent laboratories reproduced every published count and interval.")


if __name__ == "__main__":
    main()
