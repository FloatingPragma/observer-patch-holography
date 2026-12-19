"""Localize positive conditional tilt using separate opening measurements."""

from hashlib import sha256
import json

import numpy as np
from scipy.stats import norm

from .read import HERE, SEEDS
from .odds import load


def run():
    records = {seed: load(seed) for seed in SEEDS}
    count = int(sum(np.count_nonzero(d["actual"]) for d in records.values()))
    assert count + 480 <= 5000
    z = float(norm.isf(0.01 / count))
    strict = float(norm.isf(0.01 / 5000))
    both = float(norm.isf(0.01 / 10000))
    raw = (HERE / "odds.json").read_bytes()
    scores = json.loads(raw)["histories"]
    histories = {}
    for seed, d in records.items():
        m = d["actual"]
        against = m * d["gradient"] < 0
        measured = m * d["next"]
        floor = measured - np.sqrt(6) * strict
        rows = []
        for idx in np.flatnonzero(against & (floor > 0)):
            rows.append(
                dict(
                    t=int(d["t"][idx]),
                    home=int(d["i"][idx]),
                    charge=int(d["q"][idx]),
                    moved=int(d["a" if m[idx] == 1 else "b"][idx]),
                    other=int(d["b" if m[idx] == 1 else "a"][idx]),
                    signed_gradient=float((m * d["gradient"])[idx]),
                    next=float(measured[idx]),
                    lower=float(floor[idx]),
                    lower_log_odds=float(floor[idx] * abs(d["close"][idx]) / 3),
                )
            )
        rec = scores[seed]["motion"]["opposed"]
        assert int(against.sum()) == rec["n"]
        histories[seed] = dict(
            moves=int(np.count_nonzero(m)),
            opposed=rec["n"],
            family=int(np.count_nonzero(against & (measured > np.sqrt(6) * z))),
            joint=len(rows),
            rows=rows,
            lower_peak=(rec["tilt"] - both * rec["se"]) / rec["n"],
        )
    return dict(
        plan=sha256((HERE / "LOCAL_PLAN.md").read_bytes()).hexdigest(),
        odds=sha256(raw).hexdigest(),
        count=count,
        z=z,
        strict=strict,
        both=both,
        histories=histories,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
