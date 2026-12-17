"""Station H or Y asks a single local presence question on each HY return."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.stationprobe import probe

OUT = Path(__file__).with_suffix(".json")
N = 1 << 30
SEED = 202612171423
DEADLINE = 23
STOPS = (16, 19, 22)
ERROR = sqrt(log(2 * 8 * DEADLINE / 1e-6) / (2 * N))


def survival(seat):
    """Column laws, including never hit so far. No access to column names at the station."""
    occ, gates, periods, _, _ = probe.hardware()
    delivered = np.hstack([probe.radii.register(k)[0] for k in ("centre", "plus")])
    state = gates[8] @ (occ[:, 8, None] * (occ[:, :8] @ delivered))
    out = [np.ones(6)]
    for _ in range(DEADLINE):
        state = periods[True][0] @ state
        state[occ[:, seat] == 1] = 0
        out.append(np.sum(abs(state) ** 2, axis=0))
    return np.array(out)


def difference(plus, minus):
    return [plus[n] - minus[n + 1] for n in STOPS]


def report():
    reg = probe.prepare()
    rng = np.random.default_rng(SEED)
    banks = []
    for name, seat in (("H", 8), ("Y", 9)):
        columns = survival(seat)
        for change, side in (("load", 1), ("transfer", -1)):
            curves = []
            for sign in (1, -1):
                s = sign / 16
                weights = probe.weights(s if side == 1 else 0, s if side == -1 else 0)
                prob = columns @ weights[:6]
                hits = rng.multinomial(N, np.r_[-np.diff(prob), prob[-1]])
                curves.append((N - np.r_[0, np.cumsum(hits[:-1])]).tolist())
            banks.append(
                {
                    "observer": name,
                    "change": change,
                    "plus_survivors": curves[0],
                    "minus_survivors": curves[1],
                    "contrasts": difference(*curves),
                }
            )
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": list(probe.HOMES),
        "seed": SEED,
        "completed_per_sign": N,
        "stops": list(STOPS),
        "banks": banks,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
