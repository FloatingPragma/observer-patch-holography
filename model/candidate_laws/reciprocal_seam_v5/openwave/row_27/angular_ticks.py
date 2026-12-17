"""Blind terminal coincidences predict counts of independently refreshed angular signs."""

import json
from functools import cache
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.stationprobe import probe as p

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171422
N = 1 << 30
CAP = 256
CHANGES = ((1, 0), (-1, 0), (0, 1), (0, -1))


def weights(u, t):
    a, b = 0.5 + u + t, 0.5 + u - t
    return np.array([a, a, 2 * (1 - a), b, b, 2 * (1 - b)]) / 4


@cache
def panel():
    incoming = np.hstack([p.radii.register(k)[0] for k in ("plus", "minus")])
    angular = []
    for axis in "XZ":
        z = p.radii.phase.raw(p.path.analyze(axis)) @ incoming
        angular.append((abs(z[:4]) ** 2).sum(axis=0))

    occ, gates, periods, _, _ = p.hardware()
    v = gates[8] @ (occ[:, 8, None] * (occ[:, :8] @ incoming))
    hits = []
    for _ in range(CAP):
        v = periods[True][0] @ v
        # Ask Y only on an H hit. Separate probabilities for single and double.
        hits.append(
            [
                np.sum(abs(v[(occ[:, 8] == 1) & (occ[:, 9] == j)]) ** 2, axis=0)
                for j in (0, 1)
            ]
        )
        v[occ[:, 8] == 1] = 0
    return np.array(angular), np.array(hits), np.sum(abs(v) ** 2, axis=0)


def coefficients():
    double = panel()[1][:, 1].sum(axis=0)
    b = double @ weights(0, 0)
    return np.array(
        [b, 4 * (double @ weights(0.25, 0) - b), 4 * (double @ weights(0, 0.25) - b)]
    )


def predict(a, b):
    origin, load, transfer = coefficients()
    u = 32 * a - 0.5
    t = (b - origin - load * u) / transfer
    return 0.75 + (u + t) / 2


def bank(rng, u16, t16):
    w = weights(u16 / 16, t16 / 16)
    signs, hit, tail = panel()
    # Independent Y-first bank. A double at a first Y hit can only occur on visit 1.
    a = int(rng.binomial(N, round(float(hit[0, 1] @ w), 13)))
    probabilities = np.r_[(hit @ w).ravel(), tail @ w]
    draws = rng.multinomial(N, probabilities.round(13))
    sample = draws[:-1].reshape(CAP, 2)
    b = int(sample[:, 1].sum())
    durations = sample.sum(axis=1)
    durations[-1] += draws[-1]
    opportunities = int(np.arange(1, CAP + 1) @ durations)
    # One independent pilot per appointment per axis. Count discordant first
    # pairs as well as the entire signed tape, using the same X draws for both.
    x, z = (signs @ w).round(13)
    pairs = int(N - durations[0])
    _, discord, two = rng.multinomial(pairs, [(1 - x) ** 2, 2 * x * (1 - x), x * x])
    xticks = int(discord + 2 * two + rng.binomial(opportunities - 2 * pairs, x))
    zticks = int(rng.binomial(opportunities, z))
    return {
        "16u": u16,
        "16t": t16,
        "Y_double": a,
        "H_double_by_cap": b,
        "H_censored": int(draws[-1]),
        "appointments": opportunities,
        "predicted_X_per_Z": round(float(predict(a / N, b / N)), 9),
        "X": xticks,
        "Z": zticks,
        "first_pairs": pairs,
        "different": int(discord),
    }


def report():
    reg = p.prepare()
    rng = np.random.default_rng(SEED)
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": list(p.HOMES),
        "seed": SEED,
        "per_monitor": N,
        "deadline": CAP,
        "B_coefficients": coefficients().round(10).tolist(),
        "trials": [bank(rng, *setting) for setting in CHANGES],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
