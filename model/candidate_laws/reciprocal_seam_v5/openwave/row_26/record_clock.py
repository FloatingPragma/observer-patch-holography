"""One tick on each new high of an oriented World comparison."""

import json
from hashlib import sha256
from math import log, sqrt
from pathlib import Path

import numpy as np

from .station_ratio import PIN, SOURCE

OUT = Path(__file__).with_suffix(".json")
ATTEMPTS = 1 << 22
WAITS = 1 << 14
SEED = 202612171416
ALPHA = 1e-8
BATCH = 1 << 16
PAIRS = ((12, 14), (14, 18))


def inputs():
    tape = SOURCE.read_bytes()
    assert sha256(tape).hexdigest() == PIN
    return json.loads(tape)


def forecast(counts, thin=1):
    """Endpoint probabilities from the registered counts, with no temporal order."""
    left, right = counts

    def side(row):
        up, down, _blank = row
        return sqrt((up + down) / (thin * sum(row))), (up - down) / (up + down)

    a, u = side(left)
    b, v = side(right)
    mu = (b * v - a * u) / (a + b)
    p = (1 + mu) / 2
    return {
        "admissions_per_attempt": (a + b) / 2,
        "offers_per_attempt": (1 / a + 1 / b) / 2,
        "forward_per_admission": max(mu, 0.0),
        "reverse_per_admission": max(-mu, 0.0),
        "forward_per_attempt": max(mu, 0.0) * (a + b) / 2,
        "forward_per_offer": max(mu, 0.0) * a * b,
        "wait_1_3_5": [p, p**2 * (1 - p), 2 * p**3 * (1 - p) ** 2],
    }


def marks(increments):
    """Positions in the admitted tape, starting at one. Time zero has height zero."""
    walk = np.empty(len(increments) + 1, dtype=np.int64)
    walk[0] = 0
    np.cumsum(increments, out=walk[1:])
    high = np.maximum.accumulate(walk)
    return np.flatnonzero(np.diff(high)) + 1


def simulate(rng, counts, thin=1, attempts=ATTEMPTS):
    """A blank writes zero on the attempt tape only if it terminates a trial."""
    limits = np.array(counts, dtype=np.int64)
    active = limits[:, :2].sum(axis=1)
    total = limits.sum(axis=1)
    signed = np.zeros(attempts, dtype=np.int8)
    offers = ties = 0
    for offset in range(0, attempts, BATCH):
        size = min(BATCH, attempts - offset)
        pending = np.arange(offset, offset + size)
        step = np.zeros(size, dtype=np.int32)
        side = rng.integers(2, size=size)
        while len(pending):
            offers += len(pending)
            draw = rng.integers(total[side])
            accept = draw < active[side]
            if thin != 1:
                accept &= rng.integers(thin, size=len(step)) == 0
            pair = rng.integers(4, size=len(step))
            step += pair == 1
            step -= pair == 2
            ties += int(np.count_nonzero(accept & (step == 0)))
            sign = np.where(draw < limits[side, 0], 1, -1)
            signed[pending[accept]] = (sign * (2 * side - 1))[accept]
            keep = ~accept & (step != 0)
            pending, step, side = pending[keep], step[keep], side[keep]

    choices = signed[signed != 0]
    high, low = marks(choices), marks(-choices)
    waits = np.diff(np.r_[0, high])
    return {
        "attempts": attempts,
        "offers": offers,
        "admissions": len(choices),
        "ties": ties,
        "net": int(choices.sum()),
        "forward": len(high),
        "reverse": len(low),
        "completed_waits_tested": min(len(high), WAITS),
        "wait_1_3_5": [int(sum(waits[:WAITS] == j)) for j in (1, 3, 5)],
        "censored_final_wait": int(len(choices) - (high[-1] if len(high) else 0)),
        "first_24_attempts": signed[:24].tolist(),
        "first_12_waits": waits[:12].tolist(),
        "attempt_sign_sha256": sha256(signed.tobytes()).hexdigest(),
    }


def bound(n):
    return sqrt(2 * log(2 / ALPHA) / n)


def run():
    data = inputs()
    rng = np.random.default_rng(SEED)
    cases = []
    for lower, upper in PAIRS:
        for name in ("load", "transfer"):
            for arm in ("negative", "positive"):
                sites = data["channels"][name]["sites"]
                counts = [sites[str(i)][arm]["answers"] for i in (lower, upper)]
                for thin in (
                    (1, 2) if (upper, name, arm) == (18, "load", "positive") else (1,)
                ):
                    cases.append(
                        {
                            "settings": [lower, upper],
                            "source": name,
                            "arm": arm,
                            "thin": thin,
                            "counts": counts,
                            "prediction": forecast(counts, thin),
                            "record": simulate(rng, counts, thin),
                        }
                    )
    return {
        "source_sha256": PIN,
        "manifest": data["registration"]["manifest"],
        "extract": data["registration"]["extract"],
        "seed": SEED,
        "batch": BATCH,
        "cases": cases,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(run(), indent=2) + "\n")
