"""Probe substitution on the Level 202 World two-port experiment."""

import json
from pathlib import Path

import numpy as np

from . import two_port as t

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171338


def balanced():
    for a, b in t.v5.STOCKS:
        if max(t.v5.LOADS[a], t.v5.LOADS[b]) > 1:
            continue  # the free sector takes only singles and vacancies
        q = t.v5.Q[a] - t.v5.Q[b]
        if a != b and (2 - q) ** 2 == 2**2:
            yield (a, b), q


def run():
    rng = np.random.default_rng(SEED)
    out = []
    for (a, b), q in balanced():
        for d in (0, 2):
            v, late, gates = t.flight(0, d, stock=(a, b))
            u, w = t.observe(gates, v[3], "X")
            both = (abs(v) ** 2).sum(axis=0)
            row = {
                "stock": [a, b],
                "q": q,
                "d": d,
                "A": round(float(both[0]), 9),
                "X4": round(float(u - w), 9),
            }
            if (a, b) in ((4, 0), (1, 2)):
                row["A_C_late"] = t.counts(rng, [*both, late]).tolist()
                row["plus_minus_other"] = t.counts(rng, [u, w, 1 - u - w]).tolist()
            out.append(row)
    return {
        "registration": t.sky.registration(),
        "attempts": t.TRIALS,
        "seed": SEED,
        "deadline": t.STOP,
        "runs": out,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
