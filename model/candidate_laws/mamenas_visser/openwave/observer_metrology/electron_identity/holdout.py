"""Read the exchange-parity witness at every eligible seam of the untouched held spheres."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest

from ..field import live
from . import instrument as inst

HERE = Path(__file__).resolve().parent
SHOTS = 2**18
SEEDS = (485063, 485087)
BOUND = 38400
RADIUS = float(2 * np.sqrt(np.log(2 * BOUND / 0.01) / (2 * SHOTS)))


def run():
    source = json.loads(live.SOURCE.read_bytes())
    labs = [np.random.default_rng(s) for s in SEEDS]
    bases = inst.common_bases(np.eye(3))
    edges = list(law.LABELLING)
    counts = []
    by_level = {12: [], 13: []}
    for cell in sorted(source["cells"], key=lambda row: (row["level"], row["root"], row["cell"])):
        word = sphere.first_word(cell)
        tape = sphere.steps(cell)
        rays = {p: rest.material(tape, p, 0, np.sqrt(2))[0][:, 0]
                for p in range(12) if word[p] == 0}
        local = {p: np.round([abs(b.conj().T @ r)**2 for b in bases], 14) for p, r in rays.items()}
        launches = []
        for k, (a, b) in enumerate(edges):
            if a not in rays or b not in rays:
                continue
            probabilities = local[a][:, :, None] * local[b][:, None, :]
            banks = []
            odd = []
            for rng in labs:
                tables = np.array([rng.multinomial(SHOTS, p.ravel() / p.sum()).reshape(3, 3)
                                   for p in probabilities])
                banks.append(tables.tolist())
                odd.append(float(1 - 2 * np.trace(tables, axis1=1, axis2=2).sum() / (4 * SHOTS)))
            launches.append({"edge_index": k, "labs": banks})
            by_level[cell["level"]].append({
                "root": cell["root"], "cell": cell["cell"], "ports": [a, b], "odd_weights": odd,
            })
        counts.append({"level": cell["level"], "root": cell["root"], "cell": cell["cell"],
                       "sector_word": word, "eligible_edges": launches})
    packed = {"basis_order": ["coordinate", "Fourier-0", "Fourier-1", "Fourier-2"],
              "edge_order": edges, "starts_per_basis": SHOTS, "cells": counts}
    raw_bytes = json.dumps(packed, separators=(",", ":"), allow_nan=False).encode()
    summaries = []
    for level, observations in by_level.items():
        cells = sum(row["level"] == level for row in counts)
        best = max(observations, key=lambda x: min(x["odd_weights"]))
        min_and_max = [[min(r["odd_weights"][lab] for r in observations),
                        max(r["odd_weights"][lab] for r in observations)] for lab in range(len(labs))]
        summaries.append({
            "level": level, "cells": cells, "offered": cells * len(edges),
            "eligible": len(observations), "excluded_by_recorded_sector": cells * len(edges) - len(observations),
            "resolved_above_separable_bound_in_both_labs":
                sum(min(r["odd_weights"]) - RADIUS > 0.5 for r in observations),
            "best_common_witness": best, "best_common_lower_bound": min(best["odd_weights"]) - RADIUS,
            "odd_weight_range_per_lab": min_and_max,
        })
    n = 4 * len(labs) * sum(row["eligible"] for row in summaries)
    if n > BOUND:
        raise ArithmeticError("The holdout exceeded its predeclared comparison budget")
    report = {
        "schema": "oph.mv.held-bond-census.v1", "seeds": SEEDS,
        "starts_per_basis": SHOTS, "coverage": 0.99,
        "coincidence_banks": n, "original_terminations": n * SHOTS,
        "odd_weight_error": RADIUS, "levels": summaries,
        "archive_source_sha256": hashlib.sha256(live.SOURCE.read_bytes()).hexdigest(),
        "protocol_sha256": hashlib.sha256((HERE / "HOLDOUT_PROTOCOL.md").read_bytes()).hexdigest(),
        "counts_contents_sha256": hashlib.sha256(raw_bytes).hexdigest(),
    }
    return report, raw_bytes


def replay(check, write):
    report, raw_bytes = run()
    text = json.dumps(report, indent=1, allow_nan=False) + "\n"
    summary, raw = HERE / "holdout_results.json", HERE / "holdout_counts.json.gz"
    if check and (text != summary.read_text() or raw_bytes != gzip.decompress(raw.read_bytes())):
        raise SystemExit("The held sphere parity observations differ from the receipts")
    if write:
        summary.write_text(text)
        raw.write_bytes(gzip.compress(raw_bytes, mtime=0))
    print(f"{sum(row['eligible'] for row in report['levels']):,} held sphere bonds reproduced, "
          f"from {sum(row['offered'] for row in report['levels']):,} offered.")
