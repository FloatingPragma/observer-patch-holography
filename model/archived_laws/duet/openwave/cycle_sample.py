"""Sample the local first-encounter detector conditional on its age. See CYCLE.md."""

from copy import deepcopy
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch
from ..receipts import same
from . import cycle

RECEIPT = Path(__file__).with_suffix(".json")
SEED = 21122030
COUNT = 2**19


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    rng = np.random.default_rng(SEED)
    sim, op, _, _ = cycle.launch(law.graph(), 1)
    rates, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(6))
    reference = cycle.verify()["panels"][0]["samples"]
    bins = []
    for ticks in (1, 25, 50, 75, 101):
        target = next(row for row in reference if row["ticks"] == ticks)
        # A computational mixture for the marginal count of waits only. Keep
        # the coherent input intact when evolving conditional on the count.
        initial = sim.hands[6]
        p = np.where(rng.random(COUNT) < abs(initial[0]) ** 2, rates[0], rates[1])
        counts = np.bincount(rng.negative_binomial(ticks, p))
        total = [0, 0]
        for waits, size in enumerate(counts):
            if not size:
                continue
            ray = initial * ready ** (ticks - 1) * wait**waits
            ray /= np.linalg.norm(ray)
            # Condition the actual final hold and next read with compare().
            trial = deepcopy(sim)
            trial.hands[6] = ray
            row, _ = trial.compare(op, Branch((0, 0)))
            assert row["before"] == row["after"] and row["outcome"] == "odd"
            probability = cycle.binary(trial, trial.hands[6])
            # Erasure between scores equals averaging the two opposite phases.
            trial = deepcopy(sim)
            trial.hands[6] = ray
            trial.hands[6, 0] *= -1
            trial.compare(op, Branch((0, 0)))
            erased = (probability + cycle.binary(trial, trial.hands[6])) / 2
            for i, rate in enumerate((probability, erased)):
                total[i] += int((rng.random(size) < rate).sum())
        scores = []
        for hits, key in zip(total, ("ready", "erased"), strict=True):
            rate = target[key]
            scores.append((hits - COUNT * rate) / sqrt(COUNT * rate * (1 - rate)))
        bins.append(
            dict(ticks=ticks, wait_histogram=counts.tolist(), ready=total, standard_errors=scores)
        )
    return dict(seed=SEED, per_age=COUNT, bins=bins)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Conditional clock draws changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
