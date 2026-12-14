"""Two active visits per first-arrival probe, with randomized start times."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..consensus import area_action as a, duration_source as d, volume_response as v
from ..row_26 import patch_charge as c

OUT = Path(__file__).with_suffix(".json")
DELAYS = (0, 1, 2, 4, 6)
BOTH = np.array([2, 3, 2, 0, 0]) / 7
FIXED = np.array([16, 0, 0, 15, 4]) / 35


def pulse(rho, n, visits):
    # The next active pair contains the sender. Keep the opposite pair intact.
    j = 1 - (n % 2)
    pair = a.pair(rho, j)
    raw = np.zeros((3, 2))
    for x in v.settings():
        detector = v.endpoint(x, a.PAIR, 1 - j)
        for k, stock in enumerate([v.MIXED, x]):
            trial = v.endpoint(stock, pair, j)
            for lag in range(3):
                raw[lag, k] += a.mean(trial, detector) / 12
                gate = visits[(n + lag) % 2]
                if lag < 2:
                    trial = gate @ trial @ gate.conj().T
    return raw


def measure(rho, visits):
    rates = []
    for n in range(7):
        if n in DELAYS:
            rates.append(pulse(rho, n, visits))
        g = visits[n % 2]
        rho = g @ rho @ g.conj().T
    end = np.array(rates)[:, 2, :]
    return dict(
        blank_tag_by_delay_lag=np.array(rates).tolist(),
        either_end=(BOTH @ end).tolist(),
        fixed_12_to_0=(FIXED @ end).tolist(),
    )


def run():
    chart = a.check_chart()
    data = json.loads(c.OUT.read_bytes())
    d.check(chart, data["source"])
    visits = a.layer_matrices()
    branches = list(d.branches(d.setup(visits)[0]))
    w = data["reference"]["weights"]
    ref = sum(x * p for x, p in zip(w, branches, strict=True))
    trials = {"reference": measure(ref, visits)}
    for word in ["211", "112"]:
        r = a.WORDS.index(tuple(map(int, word)))
        trials[word] = measure(a.project(a.IDENTITY[r]), visits)
    return dict(
        source=chart,
        patch_charge_sha256=sha256(c.OUT.read_bytes()).hexdigest(),
        delays=list(DELAYS),
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
