"""Acquire the terminal sector/address and distant spin records of the retained dipole test."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from ...observer_metrology.electron_spin import __main__ as charged
from ..handed_relay.instrument import routes
from .instrument import ARMS, branches, spin_vector, template


HERE = Path(__file__).resolve().parent
N = 2**24
SEEDS = (405311, 405331)
BUDGET = 32768
LOG = math.log(2 * BUDGET / .01)
GROUPS = ("home_stayed", "home_returned", "in_transit", "remote")


def binary_json(obj):
    return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode()


def counts_for(history, survival, rng):
    conditional = np.array([row[3] * row[4] for row in history]).transpose(1, 0, 2)
    counts = []
    refused = []
    for table in conditional:
        law = np.append((survival * table).ravel(), 1 - survival)
        if min(law) < 0 or abs(law.sum() - 1.) > 2e-12:
            raise ArithmeticError("terminal or enrollment probabilities incomplete")
        canonical = law.round(14)
        drawn = rng.multinomial(N, canonical / canonical.sum())
        counts.append(drawn[:-1].reshape(table.shape))
        refused.append(int(drawn[-1]))
    return conditional, np.array(counts), refused


def signed(table):
    return (table[:, 0] - table[:, 2]) / table.sum(axis=1)


def compare(positive, negative, mask):
    (ap, ac), (bp, bc) = positive, negative
    pa, pb = (table[:, mask, :].sum(axis=1) for table in (ap, bp))
    ca, cb = (table[:, mask, :].sum(axis=1) for table in (ac, bc))
    if min(ca.sum(axis=1).min(), cb.sum(axis=1).min()) == 0:
        raise ArithmeticError("empty simulated conditional cohort")
    delta = signed(ca) - signed(cb)
    radius = np.sqrt(2 * LOG / ca.sum(axis=1)) + np.sqrt(2 * LOG / cb.sum(axis=1))
    return {
        "admitted_group_fraction": round(float(pa.sum(axis=1)[0]), 10),
        "exact_spin_difference": (signed(pa) - signed(pb)).round(10).tolist(),
        "measured_difference": delta.round(8).tolist(),
        "simultaneous_half_width_upper": (np.ceil(radius * 1e8) * 1e-8).tolist(),
        "positive_axis_denominators": ca.sum(axis=1).tolist(),
        "negative_axis_denominators": cb.sum(axis=1).tolist(),
    }


def study():
    tag, survival, standard, clock = charged.source()
    if tag != 1 or not np.isclose(np.linalg.norm(spin_vector(standard)), 1):
        raise ArithmeticError("charged source selection failed")
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    raw = []
    panels = []
    extrema = defaultdict(list)
    for path in routes():
        for stop in ("outward", "out_and_back"):
            for arm in ARMS:
                entries = {"path": list(path), "stop": stop, "service": arm, "hands": []}
                prepared = [[], []]
                for hand in (1, -1):
                    tree = branches(path, stop == "out_and_back", arm, hand, standard)
                    rows = {"hand": hand, "stations": []}
                    if hand == 1:
                        entries["words"] = [row[0] for row in tree]
                        entries["mark_at_terminal"] = [path[r[1]] for r in tree]
                        groups = np.array([row[2] for row in tree])
                    elif [row[0] for row in tree] != entries["words"]:
                        raise ArithmeticError("unequal disposition lists")
                    for lab, rng in enumerate(rngs):
                        p, counts, rejected = counts_for(tree, survival, rng)
                        prepared[lab].append((p, counts))
                        rows["stations"].append({"refused": rejected, "counts": counts.tolist()})
                    entries["hands"].append(rows)
                raw.append(entries)
                labs = []
                for lab, (plus, minus) in enumerate(prepared):
                    record = {}
                    for group in GROUPS:
                        mask = groups == group
                        if not mask.any():
                            continue
                        item = compare(plus, minus, mask)
                        record[group] = item
                        for axis, (exact, measured, radius) in enumerate(zip(
                                item["exact_spin_difference"], item["measured_difference"],
                                item["simultaneous_half_width_upper"], strict=True)):
                            extrema[(arm, group, axis)].append((exact, measured, radius))
                    labs.append(record)
                panels.append({"path": list(path), "stop": stop, "arm": arm, "labs": labs})
    bounds = {}
    for (arm, group, axis), values in extrema.items():
        vals = np.array(values)
        bounds[f"{arm}/{group}/{axis}"] = {
            "tests": len(values), "exact_range": [min(vals[:, 0]), max(vals[:, 0])],
            "measured_range": [min(vals[:, 1]), max(vals[:, 1])],
            "worst_count_residual": float(np.max(abs(vals[:, 0] - vals[:, 1]))),
            "max_simultaneous_half_width": float(max(vals[:, 2])),
            "resolved_nonzero": int(sum(abs(vals[:, 1]) > vals[:, 2])),
        }
    return {
        "schema": "mv.ow05.retained-dipole.1", "tag": tag, "admission_probability": survival,
        "public_source_stops": clock, "starts_per_hand_axis_station_setting": N,
        "sampler_seeds": SEEDS, "simultaneous_budget_for_individual_means": BUDGET,
        "measured_individual_means": 2 * sum(entry["tests"] for entry in bounds.values()),
        "counting_error_family": .01, "axes": ["x", "y", "z", "tracked core or host z"],
        "six_remote_ports": sorted({p[-1] for p in routes()}),
        "coordinate_dipole_vectors_in_standard": {
            str(p[-1]): template(p, spin_vector(standard)).round(10).tolist() for p in routes()
        },
        "ranges": bounds, "panels": panels,
    }, {"word_code": "x/y plus/minus crossed sign; capitals move the tagged sector, lower case stays",
        "counts_axes": ["axis", "exact public word", "plus,zero,minus"],
        "source_self_signs": "++ on every attempted contact", "panels": raw}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result, records = study()
    if result["measured_individual_means"] > BUDGET:
        raise ArithmeticError("insufficient simultaneous counting budget")
    raw = binary_json(records)
    result["raw_uncompressed_sha256"] = sha256(raw).hexdigest()
    encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
    receipt, banks = HERE / "results.json", HERE / "counts.json.gz"
    if args.check:
        if receipt.read_text() != encoded or gzip.decompress(banks.read_bytes()) != raw:
            raise SystemExit("the retained dipole receipt differs")
    else:
        banks.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
        receipt.write_text(encoded)
    print("Reproduced both stations, all 20 paths, all occupations and three services.")


if __name__ == "__main__":
    main()
