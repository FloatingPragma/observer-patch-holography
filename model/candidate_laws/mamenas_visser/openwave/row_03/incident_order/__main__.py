"""Compare same-seam, isotropic and radial endpoint turns at equal visit counts."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from .enclosure import contraction_bounds

RECEIPT = Path(__file__).with_name("results.json")
PORT = 0
EDGES = tuple(sorted(e for seam in law.LABELLING if PORT in seam for e in (seam, seam[::-1])))
SHOTS = 3 * 2**20
VISITS = (0, 1, 4, 16, 64, 256, 1024)


def booking():
    # SWAP plus probabilities for two pure copies, two hosts, and one of each.
    rng = np.random.default_rng(240113)
    counts = rng.binomial(SHOTS, [1., 2 / 3, 2 / 3]).tolist()
    numerator = 2 * (counts[0] + counts[1] - 2 * counts[2])
    if not 0 < numerator <= 2 * SHOTS:
        raise ValueError("this bank returned a clipped or zero setting")
    return counts, numerator


def conjugation(u):
    return np.kron(u, u.conj())


def panels(step, source):
    rows = {}
    for n in VISITS:
        rho = (np.linalg.matrix_power(step, n) @ source.ravel()).reshape(3, 3)
        click = np.trace(source @ rho).real
        # Independent service orders give two independent copies of the averaged output.
        plus = (1 + np.trace(rho @ rho).real) / 2
        rows[str(n)] = {"linear_yes_no": [round(float(p), 10) for p in (click, 1 - click)],
                        "independent_swap_plus_minus": [round(float(p), 10) for p in (plus, 1 - plus)]}
    return rows


def run_sector(sector, numerator):
    original, conjugate = law.port_vectors()
    vectors = (original, conjugate)[sector]
    radial_axis = vectors[PORT] / np.linalg.norm(vectors[PORT])
    transverse = np.cross(radial_axis, np.eye(3)[np.argmin(np.abs(radial_axis))])
    transverse /= np.linalg.norm(transverse)
    source = np.outer(transverse, transverse)
    source6 = np.zeros((6, 6))
    block = slice(3 * sector, 3 * sector + 3)
    source6[block, block] = source
    host = law.SECTORS[sector] / 3
    s = np.sqrt(numerator / SHOTS)
    instruments = [law.seam_kraus(edge, s) for edge in EDGES]
    native = [ops[sector][block, block] for ops in instruments]
    average = np.mean([conjugation(u) for u in native], axis=0)
    angle = np.arccos((np.trace(native[0]).real - 1) / 2)
    radial = expm(-angle * law.hat(radial_axis))
    for u, ops in zip(native, instruments, strict=True):
        if not np.isclose(np.trace(u), np.trace(radial), rtol=0, atol=1e-13):
            raise ArithmeticError("radial control does not preserve the angle")
        if not np.allclose(law.channel(ops, host), host, rtol=0, atol=1e-13):
            raise ArithmeticError("host changed under registered service")
    # Audit the compressed propagation against 100 ordered pairs of literal
    # six-level services on every matrix unit of the enrolled triplet.
    for i, j in itertools.product(range(3), repeat=2):
        unit = np.zeros((6, 6))
        unit[3 * sector + i, 3 * sector + j] = 1
        total = np.zeros((6, 6), dtype=complex)
        for first in instruments:
            carried = law.channel(first, unit)
            for second in instruments:
                total += law.channel(second, carried)
        compressed = (average @ average @ unit[block, block].ravel()).reshape(3, 3)
        if not np.allclose(total[block, block] / len(EDGES)**2, compressed, rtol=0, atol=1e-13):
            raise ArithmeticError("two-visit enumeration disagrees with the average")
    rng = np.random.default_rng(42239)
    indices = rng.integers(len(EDGES), size=16)
    rho = source6.copy()
    for index in indices:
        rho = law.channel(instruments[index], rho)
    p = law.probability(rho, source6)
    purity = np.trace(rho @ rho).real
    if not np.isclose(purity, 1, rtol=0, atol=1e-13):
        raise ArithmeticError("a shared history lost polarization purity")
    return {
        "radians_per_visit": round(float(angle), 10),
        "isotropic": panels(average, source),
        "repeated_order": panels(conjugation(native[0]), source),
        "radial_control": panels(conjugation(radial), source),
        "uniform_host_linear_yes_no": [1 / 3, 2 / 3],
        "shared_order_pure_twins_swap_plus_minus": [1, 0],
        "example_shared_order": {"indices": indices.tolist(), "terminal_yes_probability": round(p, 10),
                                 "terminal_sampled_yes": bool(rng.random() < p)},
        "frobenius_upper_bounds": contraction_bounds(original, EDGES, sector, numerator, SHOTS),
    }


def run():
    counts, numerator = booking()
    return {"candidate_sha256": hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
            "port": PORT, "ordered_incident_edges": EDGES,
            "booking": {"shots_each": SHOTS, "plus_aa_bb_ab": counts, "squared_contrast_numerator": numerator,
                        "squared_contrast_denominator": SHOTS,
                        "squared_contrast_99pct_halfwidth": round(float(np.sqrt(12 * np.log(200) / SHOTS)), 9)},
            "sectors": [run_sector(sector, numerator) for sector in (0, 1)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--record", action="store_true", help="create the first receipt")
    mode.add_argument("--check", action="store_true", help="recompute without overwriting the receipt")
    args = parser.parse_args()
    encoded = json.dumps(run(), indent=2) + "\n"
    if args.record:
        with RECEIPT.open("x", encoding="utf-8") as out:
            out.write(encoded)
    elif encoded != RECEIPT.read_text(encoding="utf-8"):
        raise SystemExit("incident-order receipt mismatch")
    print("Incident-order comparison verified.")


if __name__ == "__main__":
    main()
