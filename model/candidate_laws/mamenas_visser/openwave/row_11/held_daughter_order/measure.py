"""Test whether held parent and daughter records fix three mass-blind orbital ranks."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
import math

import numpy as np

from ...observer_atlas.smart_batch.continuity import record
from ...row_24.current_coincidence import coherent_arrival as face
from ...row_24.current_coincidence.measure import actual_source, bank
from .extract import HERE, encoded

SHOTS = 2**20
FAMILY = 2**14
SEEDS = (111321, 111329)
LINES = (0, 1, 2)
TAG_FLOOR = .60
ARMS = ("coherent", "flag_before_final", "posted_service")
MODES = ("emitted", "axial")
TOL = 1e-12


def radius(starts):
    return math.sqrt(math.log(2 * FAMILY / .01) / (2 * starts)) + TOL


def agree_tag(counts):
    choice = np.argmax(counts, axis=-1)
    if choice[0] == choice[1] and min(counts[:, choice[0]]) / SHOTS - radius(SHOTS) > TAG_FLOOR:
        return int(choice[0])
    return None


def face_law(stocks, arm, turns):
    basis = np.eye(3)
    start = np.einsum("a,b,c->abc", *stocks)
    law = np.array([record(face.run_word(start, word, turns, arm), basis) for word in face.WORDS])
    if arm == "posted_service":
        law /= len(face.WORDS)
        np.testing.assert_allclose(law[:, 3:9], 0, atol=TOL, rtol=0)
    else:
        independent = np.array([record(face.paths(stocks, word, turns, arm), basis) for word in face.WORDS])
        np.testing.assert_allclose(law, independent, atol=TOL, rtol=0)
        # All three positive signs book identity turns. A mark at the receiver is the old stock.
        all_plus = law[face.WORDS.index((1, 1, 1)), 6:9]
        overlap = abs(np.vdot(stocks[1], stocks[2]))**2
        expected = (5 + 4*overlap)/64 if arm == "coherent" else (3 + 2*overlap)/64
        assert abs(all_plus.sum() - expected) < TOL
        np.testing.assert_allclose(all_plus, all_plus.sum() * abs(stocks[0][3:])**2, atol=TOL, rtol=0)
    np.testing.assert_allclose(law.sum(), 1, atol=TOL, rtol=0)
    np.testing.assert_allclose(law[:, 9:], 0, atol=TOL, rtol=0)
    return law


def tally(rng, source, law):
    source_tape = bank(rng, source, SHOTS)
    arrivals = np.array([bank(rng, law, int(n)) for n in source_tape[:, 1, 2]])
    assert source_tape.sum() == SHOTS and arrivals.sum() == source_tape[:, 1, 2].sum()
    return {"source": source_tape.tolist(), "contact_sign_and_read": arrivals.tolist()}, arrivals[:, :, 6:9].sum(axis=(0, 1))


def order_report(hits, stocks):
    rates = [None if n == 0 else list(row / (SHOTS*n)) for row, n in zip(hits, stocks, strict=True)]
    uncertainty = [None if n == 0 else radius(SHOTS*n) for n in stocks]
    arrows = []
    differences = {}
    for a, b in combinations(LINES, 2):
        if stocks[a] and stocks[b]:
            centre = rates[a][b] - rates[b][a]
            error = uncertainty[a] + uncertainty[b]
            differences[f"{a}->{b}"] = [centre - error, centre + error]
            if centre > error:
                arrows.append((a, b))
            if centre < -error:
                arrows.append((b, a))
    ranks = [r for r in permutations(LINES) if all(r.index(a) > r.index(b) for a, b in arrows)]
    return {"original_starts": (SHOTS * stocks).tolist(), "line_frequencies": rates,
            "radius_99": uncertainty, "forward_minus_reverse_99": differences,
            "arrows": arrows, "allowed_low_to_high_ranks": ranks}


def run():
    path = HERE / "sources.json.gz"
    source_bytes = gzip.decompress(path.read_bytes())
    windows = json.loads(source_bytes)["levels"]
    (neutral, _), _ = face.references()[0]
    _, admission, emitted, source = actual_source("emitted")
    np.testing.assert_allclose(emitted, np.outer(neutral[:, 2], neutral[:, 2].conj()), atol=TOL, rtol=0)
    np.testing.assert_allclose(admission, source[:, 1, 2], atol=TOL, rtol=0)
    turns = {(tick, sign): sum(face.law.seam_kraus(tuple(face.PORTS[p] for p in pair),
                                                 math.sqrt(2) if sign < 0 else 0))
             for tick, pair in enumerate(face.PAIRS) for sign in face.SIGNS}
    rngs = [[np.random.default_rng(stream) for stream in np.random.SeedSequence(seed).spawn(2)] for seed in SEEDS]
    levels = {}
    unique_orders = []
    for level, survey in windows.items():
        stock_counts = np.zeros(3, dtype=int)
        hits = np.zeros((len(MODES), len(ARMS), len(SEEDS), 3, 3), dtype=int)
        donors = []
        for window in survey:
            for cell in window["donors"]:
                port, _, stocks = face.recovered(cell)
                donor = stocks[0]
                tag_counts = np.array([bank(parent, abs(donor[3:])**2, SHOTS) for parent, _ in rngs])
                tag = agree_tag(tag_counts)
                row = {"source": [level, cell["cell"], port], "parent_line_counts": tag_counts.tolist(),
                       "tag": tag, "detectors": {}}
                if tag is not None:
                    stock_counts[tag] += 1
                for m, (mode, incident) in enumerate(zip(MODES, (neutral[:, 2], neutral[:, 1]), strict=True)):
                    row["detectors"][mode] = {}
                    for a, arm in enumerate(ARMS):
                        law = face_law((donor, incident, neutral[:, 1]), arm, turns)
                        tapes = []
                        for station, (_, detector) in enumerate(rngs):
                            # The axial arm uses a separate matched admission device.
                            tape, read = tally(detector, source, law)
                            tapes.append(tape)
                            if tag is not None:
                                hits[m, a, station, tag] += read
                        row["detectors"][mode][arm] = tapes
                donors.append(row)
        reports = {mode: {arm: [order_report(hits[m, a, i], stock_counts) for i in range(len(SEEDS))]
                          for a, arm in enumerate(ARMS)} for m, mode in enumerate(MODES)}
        unique_orders.extend(r["allowed_low_to_high_ranks"] for r in reports["emitted"]["coherent"])
        levels[level] = {"donors": donors, "tagged_by_line": stock_counts.tolist(),
                         "tag_refusals": len(donors) - int(stock_counts.sum()), "order": reports}
    assert sum(len(r["donors"]) for r in levels.values()) * 6 + len(levels) * 2*3*2*9 < FAMILY
    shared_order = None
    if all(all(level["tagged_by_line"]) for level in levels.values()):
        if len(unique_orders[0]) == 1 and all(r == unique_orders[0] for r in unique_orders):
            shared_order = unique_orders[0][0]
    return {"source_excerpt_sha256": sha256(source_bytes).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "seeds": SEEDS, "starts_per_bank": SHOTS, "tag_floor": TAG_FLOOR, "words": face.WORDS,
            "ports": face.PORTS, "shared_order_low_to_high": shared_order, "levels": levels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = encoded(result)
    path = HERE / "records.json.gz"
    if args.write:
        with path.open("xb") as target:
            target.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Held daughter records differ")
    for level, row in result["levels"].items():
        print(level, row["tagged_by_line"], row["tag_refusals"])
        for mode, scopes in row["order"].items():
            for arm, reports in scopes.items():
                print(mode, arm, [r["arrows"] for r in reports])
    print("Shared low-to-high order:", result["shared_order_low_to_high"])


if __name__ == "__main__":
    main()
