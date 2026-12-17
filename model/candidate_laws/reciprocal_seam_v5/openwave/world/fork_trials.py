"""Predict held arrivals from two marks at E on independently sampled releases."""

import json
from pathlib import Path

import numpy as np

from . import fork, fork_bounds

SEED = 1600534733
N = 2**24
OUT = Path(__file__).with_name("fork_trials.json")


def cohorts(data):
    flat = np.full(4, 0.25)
    change = np.array(data["unit_x_shift_at_fixed_D_and_count"])
    return {
        "fair": flat,
        "inside_60_percent": np.array([0.20, 0.30, 0.20, 0.30]),
        "unequal": np.array([0.12, 0.27, 0.38, 0.23]),
        "fixed_low": flat - 0.1 * change,
        "fixed_high": flat + 0.1 * change,
    }


def forecast(data, frequencies):
    p, t, x = np.array(data["E_to_D_count_x"]) @ frequencies
    short = np.array(data["E_to_C_D_at_2_3_4"]) @ frequencies
    return np.r_[p, t, x, short]


def run():
    fork.registration()
    rng = np.random.default_rng(SEED)
    data = json.loads(fork_bounds.OUT.read_bytes())["strict_negative"]
    release = fork.release()
    answers = fork.sender(release)
    time = fork.first_receipts(release, 512)
    trials = {}
    for name, weights in cohorts(data).items():
        assert min(weights) > 0 and abs(sum(weights) - 1) < 1e-13
        sender_counts = rng.multinomial(N, answers @ weights)
        prediction = forecast(data, sender_counts / N)
        # A disjoint bank on the two arms with no intervening E observations.
        hits = (time @ weights).ravel()
        assert abs(hits.sum() - 1) < 1e-12
        counts = rng.multinomial(N, hits / hits.sum()).reshape(-1, 2)
        # The source check is a third bank of paired B-D input reports.
        inside = rng.binomial(N, weights[1] + weights[3])
        n = counts.sum(axis=1)
        observed = (
            np.r_[
                counts[:, 1].sum(), np.arange(1, 513) @ n, inside, counts[1:4].ravel()
            ]
            / N
        )
        last = int(np.flatnonzero(n)[-1]) + 1
        trials[name] = {
            "ABCD": weights.round(12).tolist(),
            "E_counts": sender_counts.tolist(),
            "predicted": prediction.round(10).tolist(),
            "observed": observed.round(10).tolist(),
            "BD_occupied": inside,
            "C_D_counts_through_last_hit": counts[:last].tolist(),
        }
    return {
        "manifest": fork.archive.stream.PIN,
        "seed": SEED,
        "copies_per_bank": N,
        "forecast_order": [
            "eventual_D",
            "first_count",
            "inside",
            "C2",
            "D2",
            "C3",
            "D3",
            "C4",
            "D4",
        ],
        "cohorts": trials,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
