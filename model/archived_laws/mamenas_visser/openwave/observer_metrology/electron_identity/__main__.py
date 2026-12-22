"""Replay the two-reader bond test and the independent partner-excluded tomography."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from ..conserved_charge import __main__ as local
from ..field import live
from . import holdout
from . import instrument as inst
from . import universal

HERE = Path(__file__).resolve().parent
SEEDS = (485037, 485051)
SHOTS = 2**22
BUDGET = 32768
COINCIDENCE_ERROR = float(np.sqrt(np.log(2 * BUDGET / 0.01) / (2 * SHOTS)))
LOCAL_COUNTS = local.HERE / "counts.json.gz"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def draw(rng, probabilities):
    p = np.maximum(probabilities.ravel().round(14), 0)
    return rng.multinomial(SHOTS, p / p.sum()).reshape(probabilities.shape)


def reduce(tables):
    counts = []
    for table in tables:
        if int(np.sum(table)) != SHOTS:
            raise ArithmeticError("An originally offered two-reader bank was lost")
        counts.append(int(np.trace(np.asarray(table).reshape(-1, 3, 3).sum(axis=0))))
    return {
        "same_counts_in_basis_order": counts,
        "odd_weight": round(1 - 2 * sum(counts) / (len(counts) * SHOTS), 8),
    }


def excluded_tomography():
    raw = json.loads(gzip.decompress(LOCAL_COUNTS.read_bytes()))
    edges = [tuple(e) for e in raw["edge_order"]]
    if edges != list(local.EDGES):
        raise ArithmeticError("Archived process tomography uses a different seam menu")
    reports = []
    for lab in raw["labs"]:
        idle = np.asarray(lab["idle"])
        response = np.asarray(lab["native_by_edge"])
        tests = []
        for p in range(12):
            for q in range(12):
                if p == q:
                    continue
                retained = [i for i, edge in enumerate(edges) if p in edge and q not in edge]
                tested = local.spectrum(response[retained], idle)
                outgoing = [edges[i][1] for i in retained if p == edges[i][0]]
                incoming = [edges[i][0] for i in retained if p == edges[i][1]]
                same_orientation = max([incoming, outgoing], key=len)[:2]
                if len(same_orientation) != 2:
                    raise ArithmeticError("Two independent native axes are required")
                tests.append({
                    "port": p, "idle_partner": q, "retained_edge_indices": retained,
                    "witness_neighbours": same_orientation, "rank": tested["rank_lower"],
                    "least_resolved": tested["least_resolved"],
                    "singular_error": round(tested["spectral_error"], 9),
                })
        reports.append({
            "seed": lab["seed"], "tests": tests,
            "minimum_rank": min(t["rank"] for t in tests),
            "minimum_resolved_singular_value": min(t["least_resolved"] for t in tests),
            "maximum_singular_error": max(t["singular_error"] for t in tests),
        })
    return reports


def acquire():
    archive = json.loads(live.SOURCE.read_bytes())
    choices = live.ring.select(archive["cells"])
    clock = json.loads(live.CLOCK.read_bytes())["clock_bits"]
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    records, reports = [], []
    for level in (12, 13):
        root, (row, centre, ring) = next((root, hit) for lev, root, hit in choices
                                        if lev == level and hit is not None)
        ports = ring[:4]
        returned, frame, fired = inst.stock(row, ports)
        edges, gates = inst.turns(ports)
        bases = inst.common_bases(frame)
        data = [{}, {}]
        summary = [{}, {}]
        for label in inst.LABELS:
            source = inst.preparation(label, returned, frame)
            for arm in inst.ARMS:
                distribution = inst.tables(inst.branches(source, gates, arm), bases, arm)
                for i, rng in enumerate(labs):
                    samples = {
                        pair: [draw(rng, table) for table in choices]
                        for pair, choices in distribution.items()
                    }
                    data[i].setdefault(label, {})[arm] = {
                        pair: [table.tolist() for table in tables] for pair, tables in samples.items()
                    }
                    summary[i].setdefault(label, {})[arm] = {
                        pair: reduce(tables) for pair, tables in samples.items()
                    }
        key = {
            "level": level, "root": root, "cell": row["cell"], "pentagon_centre": centre,
            "ports_ABCD": ports, "offered_seams": edges, "archived_turns_ABCD": fired,
        }
        reports.append({**key, "labs": summary})
        records.append({**key, "labs": data})
    raw = {
        "starts_per_basis": SHOTS, "sign_triples_in_axis_order_AA_BB_AB": inst.TRIPLES,
        "negative_bit": 1, "axis_order": "successive sign triples, local ternary A, local ternary B",
        "basis_order": ["coordinate", "Fourier-0", "Fourier-1", "Fourier-2"],
        "independent_lab_seeds": SEEDS, "levels": records,
    }
    raw_bytes = json.dumps(raw, separators=(",", ":"), allow_nan=False).encode()
    n_banks = len(reports) * len(labs) * len(inst.LABELS) * len(inst.ARMS) * len(inst.PAIRS) * 4
    if n_banks > BUDGET:
        raise ArithmeticError("The number of primary comparisons exceeds the joint bound")
    result = {
        "schema": "oph.mv.two-port-electron.v1", "seeds": SEEDS, "starts_per_basis": SHOTS,
        "coincidence_banks": n_banks, "original_terminations": n_banks * SHOTS,
        "coverage_new_coincidences": 0.99, "elementary_budget": BUDGET,
        "coincidence_probability_error": COINCIDENCE_ERROR,
        "odd_weight_error": 2 * COINCIDENCE_ERROR + 5e-9,
        "first_two_accepted_opportunities_per_lab": [
            [i for i, bit in enumerate(word, 1) if bit][:2] for word in clock
        ],
        "archive_source_sha256": digest(live.SOURCE), "clock_sha256": digest(live.CLOCK),
        "process_tomography_gzip_sha256": digest(LOCAL_COUNTS),
        "protocol_sha256": digest(HERE / "PROTOCOL.md"),
        "counts_contents_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "levels": reports, "partner_excluded_tomography": excluded_tomography(),
    }
    return result, raw_bytes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true")
    action.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result, encoded = acquire()
    output = json.dumps(result, indent=1, allow_nan=False) + "\n"
    counts, summary = HERE / "counts.json.gz", HERE / "results.json"
    if args.check:
        if output != summary.read_text() or encoded != gzip.decompress(counts.read_bytes()):
            raise SystemExit("Two-reader outcomes or partner-excluded tomography differ from the receipts")
    if args.write:
        summary.write_text(output)
        counts.write_bytes(gzip.compress(encoded, mtime=0))
    print(f"{result['coincidence_banks']} two-reader banks and 264 partner-excluded "
          f"tomographic spectra reproduced; {result['original_terminations']:,} terminations.")
    holdout.replay(args.check, args.write)
    universal.replay(args.check, args.write)


if __name__ == "__main__":
    main()
