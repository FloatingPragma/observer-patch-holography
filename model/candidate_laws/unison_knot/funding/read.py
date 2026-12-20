"""Blind first-write predictions, followed by estimates on delivered meters."""

from collections import Counter
from hashlib import sha256
import json
from math import sqrt

import numpy as np

from ...chime import ports
from ...unison_reply import front, packet
from . import acquire

# Positive small drive, matched trial 1000/0/1. No old closing meter enters.
OPENING = "50e714df6e102345fcd338738dff2dac55915a55391bac3d05088789f242b0ef"
LOADS = [1, 2, 1, 1, 1, 1, 0, 1, 2, 2, 0, 1, 1, 1, 1, 0, 1, 1, 1, 0]
BALLOTS = [16, 14, 4, 18, 17, 12, 19, 0, 1, 2, 8, 7, 13, 6, 11, 15, 5, 9, 10, 3]
GAINS = (
    [1, 1, 0, 0, 0, -1, 0, -1, 0, 0, -1, 0, 0, 0, 0]
    + [0, 0, 0, 0, 1, 1, -1, 0, 0, 0, 0, -1, 1, 0, 0]
)
V60 = np.array(
    [30, -25, -47, 0, 12, 2, 43, 6, -25, -56, 30, -7, -5, 0, 12, 25, 14, -8, -7, 6]
)
U = np.array([1, 0, 0, -1] + [0] * 16)
POTENTIAL = (24 / 25) * (1 - sqrt(3) / 2)


def forecast(info, lab, lo, hi):
    """Check the witness on one opening, with no access to closing readings."""
    if info["initial_loads"] != LOADS or info["ballots"] != BALLOTS:
        raise ValueError("opening loads or ballots")
    offers = np.asarray([lo, hi], dtype="<f8")
    if sha256(offers.tobytes()).hexdigest() != OPENING:
        raise ValueError("opening offers")
    mesh = front.field.layout(info)
    z = (lo - hi) / sqrt(12)
    links = front.field.pulses(ports.H[mesh.port], z)
    tr, _ = front.field.loops_and_gradient(mesh, links)
    cost = 1.2 * np.sum(1 - tr[:, [0, 2]].sum(axis=1) / 5)
    if not np.isclose(cost, POTENTIAL, atol=1e-12, rtol=0):
        raise ValueError("opening potential")
    words = front._words(info)[:1]
    f = front._gains(mesh, words, lab[None])[0]
    if f.tolist() != GAINS:
        raise ValueError("first transfers")
    D = np.zeros((20, 30), dtype=int)
    D[mesh.pair[:, 0], np.arange(30)] = 1
    D[mesh.pair[:, 1], np.arange(30)] = -1
    q = D @ f
    w, u = D.T @ V60, D.T @ U
    if (
        not np.array_equal(D @ w, 60 * q)
        or V60 @ q != 318
        or w @ w != 19080
        or U @ q != 0
        or u @ u != 6
    ):
        raise ValueError("witness")
    return w / 60, u


def panel(rows):
    if len(rows) != acquire.N:
        raise ValueError("incomplete panel")
    weights = [forecast(i, t["lab"][0], t["lo"][0], t["hi"][0]) for i, t in rows]
    for candidate in weights[1:]:
        np.testing.assert_array_equal(candidate, weights[0])
    return weights[0]


def estimate(closes, weights, target):
    """Each row is one first close, with no contribution from later writes."""
    if closes.shape != (acquire.N, 30) or not np.isfinite(closes).all():
        raise ValueError("invalid close")
    x = closes @ weights
    mean = float(x.mean())
    se = sqrt(3 * (weights @ weights) / len(x))
    interval = [mean - 3 * se, mean + 3 * se]
    return dict(
        target=target,
        mean=mean,
        meter_se=se,
        sample_se=float(x.std(ddof=1) / sqrt(len(x))),
        three_se=interval,
        includes_target=interval[0] <= target <= interval[1],
    )


def report():
    rows = list(acquire.load())
    w, u = panel(rows)
    closes = np.stack([t["close"][0] for _, t in rows])
    main = estimate(closes, w, 53 / 10)
    control = estimate(closes, u, 0)
    lower = main["three_se"][0]
    bounds = {
        "K_plus_V": sqrt(12 * POTENTIAL * 5.3),
        "staggered": sqrt(18 * POTENTIAL * 5.3),
    }
    durations = Counter(i["passes"] for i, _ in rows)
    return dict(
        receipt=packet.digest(acquire.BOOK),
        settlements=len(rows),
        writes=sum(k * v for k, v in durations.items()),
        writes_per_run={str(k): durations[k] for k in sorted(durations)},
        receiver_checks=20 * len(rows),
        opening_potential=POTENTIAL,
        minimum_central_kinetic=53 / 120,
        minimum_staggered=53 / 180,
        primary=main,
        control=control,
        upper_bounds=bounds,
        lower_exceeds_bound={k: lower > value for k, value in bounds.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
