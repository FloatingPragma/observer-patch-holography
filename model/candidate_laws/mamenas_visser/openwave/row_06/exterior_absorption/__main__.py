"""Replay and decode the two shell-absorption observers."""

import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin import (
    __main__ as charged,
)
from . import instrument


HERE = Path(__file__).resolve().parent
SHOTS = 2**30
SEEDS = [652601, 652619]
LOOKS = 3072
TAIL = 0.01 / (2 * LOOKS)
PROJECTIONS = np.array([0, 0.5, 1, 1.5, 2, 2.5, -2, -1.5, -1, -0.5])


def draw(rng, conditional, survival):
    p = np.append(survival * conditional.ravel(), 1 - survival)
    if abs(p.sum() - 1) > 2e-12 or p.min() < -2e-13:
        raise ArithmeticError("Incorrect joint booking and absorption probability")
    p = np.maximum(p.round(14), 0)
    return rng.multinomial(SHOTS, p / p.sum()).tolist()


def reading(counts):
    total = int(counts.sum())
    if not total:
        raise ValueError("No admitted detector readings")
    frequencies = counts / total
    n_odd = int(counts[1::2].sum())
    lo = beta.ppf(TAIL, n_odd, total - n_odd + 1) if n_odd else 0
    hi = beta.isf(TAIL, n_odd + 1, total - n_odd) if n_odd < total else 1
    err = math.sqrt(-math.log(TAIL) / (2 * total))
    return {
        "angular_counts": counts.tolist(),
        "n": total,
        "principal_mean": float(frequencies @ PROJECTIONS),
        "mean_radius": 4.5 * err,
        "principal_second_moment": float(frequencies @ PROJECTIONS**2),
        "second_moment_radius": 6.25 * err,
        "half_integer_count": n_odd,
        "half_integer_interval": [lo, hi],
    }


def run():
    tag, survival, positive, clock = charged.source()
    if tag != 1:
        raise ValueError("The daughter-ledger selection changed")
    radial = instrument.geometry()[0]
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    receipts = [[], []]
    labs = [{}, {}]
    for service in ("native", "endpoint_exchange"):
        for order in ("forward", "reverse"):
            for depth in (5, 10):
                word = instrument.contacts(order)[:depth]
                for name, core in (
                    ("plus", positive),
                    ("minus", positive.conj()),
                    ("off", radial[0]),
                ):
                    probabilities = instrument.joint(
                        core, word, service == "endpoint_exchange"
                    )
                    label = f"{service}/{order}/{depth}/{name}"
                    for lab, rng in enumerate(rngs):
                        counts = draw(rng, probabilities, survival)
                        if sum(counts) != SHOTS:
                            raise ArithmeticError("The source cohort is incomplete")
                        table = np.reshape(counts[:-1], (2**depth, 2, 10)).sum(axis=0)
                        receipts[lab].append([label, counts])
                        labs[lab][label] = {
                            "all": reading(table.sum(axis=0)),
                            "core_retained": reading(table[0]),
                        }
    controls = {
        "blank_second_absorber": instrument.second_absorption(positive),
        **instrument.calibration(),
    }
    for label, probabilities in controls.items():
        for lab, rng in enumerate(rngs):
            counts = draw(rng, probabilities, 1.0)
            receipts[lab].append([label, counts])
            labs[lab]["control/" + label] = reading(np.array(counts[:-1]))
    raw = (json.dumps(receipts, separators=(",", ":")) + "\n").encode()
    results = {
        "schema": "oph.mv.ow06.exterior-absorption.v1",
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "source_charged_daughter_sha256": charged.ROLE_HASH,
        "source_sphere_bookings_sha256": charged.CYCLIC_HASH,
        "tag": tag,
        "source_clock_opportunities": clock,
        "source_accepted_ticks": 64,
        "source_survival": survival,
        "exterior_ports": list(range(1, 12)),
        "route_orders": {
            order: instrument.contacts(order) for order in ("forward", "reverse")
        },
        "starts_per_bank": SHOTS,
        "seeds": SEEDS,
        "simultaneous_confidence": 0.99,
        "look_budget": LOOKS,
        "count_order": "binary contact word; core retained/other; increasing 2J mod 10; final refusal",
        "raw_uncompressed_sha256": sha256(raw).hexdigest(),
        "labs": labs,
    }
    return json.loads(json.dumps(results, allow_nan=False)), raw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result, raw = run()
    records, summary = HERE / "counts.json.gz", HERE / "results.json"
    if args.write:
        records.write_bytes(gzip.compress(raw, mtime=0))
        summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif (
        json.loads(summary.read_bytes()) != result
        or gzip.decompress(records.read_bytes()) != raw
    ):
        raise SystemExit("Exterior angular records differ from the replay")
    print(
        "Reproduced 60 shell-absorption banks, complete booking histories and both sets of angular controls."
    )


if __name__ == "__main__":
    main()
