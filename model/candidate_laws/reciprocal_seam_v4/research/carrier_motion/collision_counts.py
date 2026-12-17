"""A fresh finite count check of the largest late velocity contrast.

The cases were selected from the calculated law before drawing these
counts. Both settings use the same number of trials within a detector.
The intervals condition on the number of terminal pairs and include
the four comparisons simultaneously.
"""

import json
from math import ceil, exp, floor, log

import numpy as np

from .registration import HERE, digest

SEED = 202612159
TRIALS = (2**23, 2**26)
LEFT = (1, 2)
RIGHT = 8
WRITE = 15
LOG_THRESHOLD = 24
LATER = HERE / "collision_later.json"
FORECAST = HERE / "collision_forecast.json"


def interval(k, n):
    # Conditional on n successes with two marks, the alternating count
    # is binomial. The two binomial exponential tails give simultaneous
    # failure probability at most 8 exp(-24) for these four readings.
    assert 0 < k < n
    x = k / n

    def end(bound):
        inside, outside = x, bound
        for _ in range(46):
            p = (inside + outside) / 2
            score = k * log(x / p) + (n - k) * log((1 - x) / (1 - p))
            if score > LOG_THRESHOLD:
                outside = p
            else:
                inside = p
        return outside

    return [floor(end(0) * 1e6) / 1e6, ceil(end(1) * 1e6) / 1e6]


def run():
    data = json.loads(LATER.read_bytes())
    assert data["forecast_sha256"] == digest(FORECAST)
    forecast = json.loads(FORECAST.read_bytes())["from_first_team"]
    rng = np.random.default_rng(SEED)
    masks = data["masks"]
    panel = data["stops"].index(WRITE)
    drop = len(data["pilots"])
    rows = []
    for bank, receiver in enumerate(data["trials"]):
        tape = np.asarray(receiver["joint"][panel], dtype=np.int64)
        for j in LEFT:
            freq = tape[j + drop, RIGHT + drop]
            # The input is the rounded joint law of all eleven patterns.
            recorded = rng.multinomial(TRIALS[bank], freq / freq.sum())
            n = sum(
                int(v)
                for key, v in zip(masks, recorded, strict=True)
                if key.bit_count() == 2
            )
            k = int(recorded[masks.index(5)] + recorded[masks.index(10)])
            report = interval(k, n)
            p = forecast["alternating"][bank][panel][j][RIGHT]
            b = forecast["two_marks"][bank][panel][j][RIGHT]
            rows.append(
                {
                    "receiver": receiver["receiver"],
                    "left": j,
                    "all_masks": recorded.tolist(),
                    "two_marks": n,
                    "alternating": k,
                    "conditional_interval": report,
                    "conditional_forecast": p / b,
                }
            )
    return {
        "manifest_sha256": data["manifest_sha256"],
        "later_sha256": digest(LATER),
        "forecast_sha256": digest(FORECAST),
        "seed": SEED,
        "write": WRITE,
        "right": RIGHT,
        "trials_per_setting": TRIALS,
        "masks": masks,
        "risk_for_rounded_law": 8 * exp(-LOG_THRESHOLD),
        "readings": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
