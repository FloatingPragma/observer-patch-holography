"""Measure every universally conserved one-port charge with native process tomography."""
import argparse
import gzip
import hashlib
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.mamenas_visser import candidate as law

HERE = Path(__file__).resolve().parent
SHOTS = 2**36
SEEDS = (419117, 419137)
EDGES = tuple(sorted(law.LABELLING))
NPREPS = 36
BANKS = 2 * ((len(EDGES) + 2) * NPREPS**2 + 1)
ERROR = math.sqrt(math.log(2 * BANKS / 0.01) / (2 * SHOTS)) + 5.1e-14


def preparations():
    basis = np.eye(6, dtype=complex)
    tags = [f"e{i}" for i in range(6)]
    rays = list(basis)
    for i, j in combinations(range(6), 2):
        for phase, name in ((1, "+"), (1j, "+i")):
            tags.append(f"e{i}{name}e{j}")
            rays.append((basis[i] + phase * basis[j]) / np.sqrt(2))
    return tags, np.array(rays)


def probabilities(rays, operators):
    # Rows label source preparations, columns label independently offered yes/no analyzers.
    response = sum(np.abs(rays.conj() @ op @ rays.T) ** 2 for op in operators).T
    if np.any(response < -1e-12) or np.any(response > 1 + 1e-12):
        raise ArithmeticError("Detector probability outside the unit interval")
    return np.clip(response.round(13), 0, 1)


def exact_cell():
    """Audit the two labelled coordinate frames and the common triplet commutant exactly."""
    x = sp.Symbol("x")
    phi = (1 + math.sqrt(5)) / 2
    symbols = {0.0: 0, 1.0: 1, -1.0: -1, phi: x, -phi: -x}
    primary, other = law.port_vectors()
    points = [sp.Matrix([symbols[float(entry)] for entry in row]) for row in primary]
    conjugate = np.array([[float(sp.sympify(a).subs(x, 1 - phi)) for a in v] for v in points])
    np.testing.assert_allclose(conjugate, other, atol=1e-15)
    if len({tuple(v) for v in points}) != 12 or len(EDGES) != 30:
        raise ArithmeticError("The two frames require twelve distinct addresses and thirty seams")
    for a, b in EDGES:
        v, w = points[a], points[b]
        for value in ((v - w).dot(v - w) - 4, v.dot(v + w) - (2 + 2*x),
                      w.dot(v + w) - (2 + 2*x)):
            if sp.rem(value, x**2 - x - 1, x) != 0:
                raise ArithmeticError("The registered edge does not have the claimed geometry")
    witnesses = []
    for port in range(12):
        outgoing = [b for a, b in EDGES if a == port]
        incoming = [a for a, b in EDGES if b == port]
        if len(outgoing) + len(incoming) != 5:
            raise ArithmeticError("The incident seam menu is incomplete")
        neighbours = max((outgoing, incoming), key=len)
        witnesses.append(neighbours[:2])

    coords = sp.symbols("a:9")
    meter = sp.Matrix(3, 3, coords)
    jx = sp.Matrix([[0, 0, 0], [0, 0, -1], [0, 1, 0]])
    jz = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    equations = sp.Matrix(list(meter*jx - jx*meter) + list(meter*jz - jz*meter))
    fixed = equations.jacobian(coords).nullspace()
    if fixed != [sp.eye(3).reshape(9, 1)]:
        raise ArithmeticError("The commutant failed its exact scalar test")
    return {"two_same_orientation_neighbours_per_port": witnesses,
            "golden_coordinate_equation": "x^2=x+1",
            "projection_in_either_frame": "v.(v+w)=2+2*x",
            "commutant_per_triplet": "span(I3)", "universal_local_dimension": 2}


def spectrum(served, idle):
    contrasts = np.vstack([(bank - idle) / SHOTS for bank in served])
    singular = np.linalg.svd(contrasts, compute_uv=False)
    error = 2 * ERROR * math.sqrt(contrasts.size)
    rank = int(np.count_nonzero(singular > error))
    return {"rank_lower": rank, "spectral_error": error,
            "least_resolved": round(float(singular[rank - 1]), 10) if rank else None,
            "largest_unresolved": round(float(singular[rank]), 10) if rank < NPREPS else None,
            "singular_values": singular.round(10).tolist()}


def acquire(seed, rays, native):
    rng = np.random.default_rng(seed)
    admitted = int(rng.binomial(SHOTS, 0.5))
    idle = rng.binomial(SHOTS, probabilities(rays, [np.eye(6)]))
    disabled = rng.binomial(SHOTS, probabilities(rays, law.SECTORS))
    measured = [rng.binomial(SHOTS, p) for p in native]
    spectra = []
    for port in range(12):
        banks = [bank for edge, bank in zip(EDGES, measured, strict=True) if port in edge]
        spectra.append({"full": spectrum(banks, idle), "one_seam": spectrum(banks[:1], idle),
                        "turn_disabled": spectrum([disabled] * len(banks), idle)})
    opposite_yes, opposite_trials = 0, 0
    for i, v in enumerate(rays):
        occupied = np.flatnonzero(np.abs(v) > 0)
        if len(set(occupied // 3)) == 1:
            receivers = slice(3, 6) if occupied[0] < 3 else slice(0, 3)
            opposite_yes += sum(int(a[i, receivers].sum()) for a in measured)
            opposite_trials += 3 * SHOTS * len(measured)
    summary = {"seed": seed, "booking": {"admitted": admitted, "refused": SHOTS-admitted},
               "opposite_sector_yes": opposite_yes, "opposite_sector_trials": opposite_trials,
               "ports": spectra}
    counts = {"seed": seed, "admitted_booking_attempts": admitted, "idle": idle.tolist(),
              "disabled": disabled.tolist(), "native_by_edge": [x.tolist() for x in measured]}
    return summary, counts


def run():
    tags, rays = preparations()
    native = [probabilities(rays, law.seam_kraus(edge, math.sqrt(2))) for edge in EDGES]
    samples = [acquire(seed, rays, native) for seed in SEEDS]
    counts = {"source_and_analyzer_order": tags, "edge_order": EDGES, "shots_per_binomial": SHOTS,
              "labs": [raw for _, raw in samples]}
    packed = gzip.compress(json.dumps(counts, separators=(",", ":")).encode(), mtime=0)
    results = {"shots_per_setting": SHOTS, "joint_counting_coverage": 0.99,
               "binomial_banks": BANKS, "simultaneous_probability_error": ERROR,
               "count_contents_sha256": hashlib.sha256(gzip.decompress(packed)).hexdigest(),
               "exact_geometry": exact_cell(), "labs": [summary for summary, _ in samples]}
    return results, packed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Replay the stored counts and reduction")
    args = parser.parse_args()
    result, counts = run()
    output = HERE / "results.json"
    raw = HERE / "counts.json.gz"
    if args.check:
        if json.loads(output.read_text()) != result or gzip.decompress(raw.read_bytes()) != gzip.decompress(counts):
            raise SystemExit("The conserved-meter records differ from the replay")
        print("The complete charge tomography, twelve port menus and both controls reproduce.")
    else:
        output.write_text(json.dumps(result, indent=2) + "\n")
        raw.write_bytes(counts)


if __name__ == "__main__":
    main()
