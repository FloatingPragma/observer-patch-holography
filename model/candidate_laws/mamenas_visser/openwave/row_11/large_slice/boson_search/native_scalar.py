"""Read the rotational scalar, antisymmetric and traceless weights of native pairs."""

import gzip
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.archive_colour_families import measure as archive


def weights_from_sign_rate(p):
    return np.array([(1 - 2 * p) / 3, p, (2 - p) / 3])


def measure_owner(owner):
    owner_id = int(owner["owner"])
    word = int(sim.source_words(202, (owner_id,), "native")[0])
    assert word == owner["sector_word"]
    sectors = (word >> np.arange(12)) & 1
    orbitals = np.eye(3)[np.zeros(12, dtype=int)]
    signs = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(1000, 33)
    posts = [(pair, pair) for pair in law.LABELLING]
    posts += [(pair, (port,)) for port, pair in owner["gateways"]]
    draw = sim.wide_draws(202)
    specimens, counts, sweeps = [], [], []
    for sweep, sign_words in enumerate(signs):
        internal = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for seam in (*internal, 30, 31, 32):
            pair, ports = posts[seam]
            k = int(sign_words[seam]).bit_count()
            p, q = pair
            if seam < 30 and sectors[p] == sectors[q]:
                u, v = orbitals[p], orbitals[q]
                prob_minus = (1 - float(u @ v) ** 2) / 2
                uniforms = draw(sweep, sim.INTERNAL, seam, (owner_id,), sim.SHOTS)
                actual = np.packbits(uniforms < prob_minus, bitorder="little")[0]
                if actual != sign_words[seam]:
                    raise ValueError("Reconstructed native pair disagrees with its posted SWAP word")
                specimens.append(np.outer(u, v))
                counts.append(k)
                sweeps.append(sweep)
            turn = sim.rotation(p, q, k)
            assert np.count_nonzero(turn.imag) == 0
            for port in ports:
                start = 3 * sectors[port]
                orbitals[port] = turn[start:start + 3, start:start + 3].real @ orbitals[port]

    pairs = np.stack(specimens)
    symmetric = (pairs + pairs.transpose(0, 2, 1)) / 2
    scalar = pairs.trace(axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    components = [scalar, pairs - symmetric, symmetric - scalar]
    predicted = np.stack([np.sum(c * c, axis=(1, 2)) for c in components])
    np.testing.assert_allclose(predicted, weights_from_sign_rate(predicted[1]), atol=1e-11, rtol=0)
    shots = len(counts) * sim.SHOTS
    measured = weights_from_sign_rate(sum(counts) / shots)
    half = sqrt(log(8 / .01) / (2 * shots))  # familywise over the four enrolled owners
    widths = half * np.array([2/3, 1, 1/3])
    endpoints = {}
    for sweep in (0, len(signs) - 1):
        selected = np.asarray(sweeps) == sweep
        endpoints[sweep + 1] = {
            "shots": int(sim.SHOTS * selected.sum()),
            "minus": int(np.asarray(counts)[selected].sum()),
            "direct_scalar_probability": float(predicted[0, selected].mean()),
        }
    return {
        "reported_row": int(owner["reported_row"]), "same_sector_internal_shots": shots,
        "minus_signs": sum(counts), "scalar_antisymmetric_traceless_measured": measured.tolist(),
        "simultaneous_99_half_widths": widths.tolist(), "direct_projector_means": predicted.mean(axis=1).tolist(),
        "first_and_final_sweeps": endpoints,
    }


def measure():
    run = json.loads(archive.RUN.read_text())
    with gzip.open(archive.RECEIPT, "rt") as source:
        document = json.load(source)
    owners = document["excerpts"]
    archive.verify_excerpt(owners, run["archive"], document["source"])
    measurements = [measure_owner(owner) for owner in owners]
    pooled = {}
    for sweep in (1, 1000):
        rows = [m["first_and_final_sweeps"][sweep] for m in measurements]
        shots = sum(r["shots"] for r in rows)
        minus = sum(r["minus"] for r in rows)
        pooled[sweep] = {
            "shots": shots, "minus": minus, "scalar_weight_from_record": float(weights_from_sign_rate(minus / shots)[0]),
            "simultaneous_99_half_width_over_two_sweeps": (2/3) * sqrt(log(4/.01)/(2*shots)),
            "direct_scalar_probability": sum(r["direct_scalar_probability"] * r["shots"] for r in rows) / shots,
        }
    return {"owners": measurements, "first_and_final_sweeps_pooled": pooled}


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2))
