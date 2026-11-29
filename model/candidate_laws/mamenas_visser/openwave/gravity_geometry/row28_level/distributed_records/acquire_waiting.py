"""Acquire waiting times to a registered physical comparison mark with two independent clocks."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402


def acquire():
    trials, cap = 131072, 128
    eye = np.eye(36)
    swap = eye.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    projector = (eye - swap) / 2
    stocks = [s / 3 for s in candidate.SECTORS]
    probs = [candidate.probability(np.kron(stocks[0], s), projector) for s in stocks]
    banks = {}
    for seed in (281453, 281471):
        rng = np.random.default_rng(seed)
        bank = {"fresh": [], "copied": []}
        for p in probs:
            remaining = trials
            hist = []
            for _ in range(cap):
                negative = int(np.count_nonzero(rng.random(remaining) < p))
                hist.append(negative)
                remaining -= negative
            first = hist[0]
            bank["fresh"].append([*hist, remaining])
            bank["copied"].append([first, *([0] * (cap - 1)), trials - first])
        banks[seed] = bank
    return {
        "max_comparisons": cap,
        "trials": trials,
        "banks": banks,
        "design_sha256": hashlib.sha256(
            (HERE / "CLOCK_DESIGN.md").read_bytes()
        ).hexdigest(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    a = cli.parse_args()
    value = json.loads(json.dumps(acquire()))
    output = HERE / "waiting.json"
    if a.write and not output.exists():
        output.write_text(json.dumps(value, indent=2) + "\n")
    if value != json.loads(output.read_bytes()):
        raise ValueError("Waiting-time records changed")
    print("Verified four native and four changed comparison clocks.")
