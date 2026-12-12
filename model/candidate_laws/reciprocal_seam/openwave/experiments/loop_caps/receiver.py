"""Infer the sign correlation from one early reading and predict later releases."""

from math import log, sqrt
import json
import numpy as np
from .pulses import GRID, HERE, require
from .release import LISTENER, SIGNALS, series

N = 2**32
SEED = 26030408


def sample(bank, v, p):
    # A pair is a tour and its global reversal on fresh independent copies.
    # The count and the conditional sum of squares are sampled, never the labels
    # of the individual pairs. The estimator only receives the mean square.
    rng = np.random.default_rng(SEED)
    same = rng.binomial(N, p)
    nc = (same * bank[0] + (N - same) * bank[1]) / v
    # A rotated N-dimensional Gaussian has its mean on the first axis.
    y = rng.chisquare(N - 1) + (rng.normal() + sqrt(nc)) ** 2
    return round(v * y / N, 12)


def infer(bank, v, y):
    span = bank[0] - bank[1]
    require(span > 0, "Equal field-square readings")
    # Separate tails of the centered chi-square, the Gaussian cross term and
    # the binomial fraction. No independence between the first two is needed.
    t = log(600)
    a = 2 * v * (sqrt(t / N) + t / N)
    b = 2 * sqrt(2 * v * max(bank) * t / N)
    err = (a + b + 1e-11) / span + sqrt(t / (2 * N))
    p = (y - v - bank[1]) / span
    return [max(0, p - err), min(1, p + err)]


def attempt(s, labels, X, P, caps, tours):
    sides = s.full.sides[s.full.index[LISTENER]]
    i, j = [labels.index(f) for f, _ in sides]

    def diff(z):
        return (z[i, i] + z[j, j] - 2 * z[i, j]) / GRID

    require(all(s.full.areas[f] == 1 for f, _ in sides), "Use regular faces")
    v = 18 * (diff(X) + diff(P) / 36) / 2
    x, y = [
        float(sum(d * list(series(s, {j: 1}, 8))[-1].get(f, 0) for f, d in sides))
        for j in SIGNALS
    ]
    bank = [(x + y) ** 2, (x - y) ** 2]
    hidden = 3 / 4
    observed = sample(bank, v, hidden)
    lo, hi = infer(bank, v, observed)
    require(0.5 < lo < hidden < hi < 1, "Sign reading unresolved")
    # Changes relative to equal random orientations, not relative to absence.
    intervals = []
    for cap in caps:
        a, b = cap["bounds"]["difference"]
        intervals.append([(lo - 0.5) * a, (hi - 0.5) * b])
    launches = tours["stations"]["9"]["inward_together_opposite_difference"]
    forecast = {}
    for n in (10, 12):
        forecast[str(n)] = {}
        for tag, (_, _, delta) in launches[n].items():
            left, right = sorted(((lo - 0.5) * delta, (hi - 0.5) * delta))
            margin = 2.1e-10 if int(tag) else 0
            forecast[str(n)][tag] = [left - margin, right + margin]
    # Open the direct path calculation only after constructing the intervals.
    held = json.loads((HERE / "histogram.json").read_text())
    targets = {}
    for row in held["contrast"]:
        key = str(row["steps"])
        targets[key] = {}
        for tag, result in row["plus_minus"].items():
            target = (hidden - 0.5) * result["initial"]
            a, b = forecast[key][tag]
            require(a <= target <= b, "Held response outside forecast")
            targets[key][tag] = target
    return dict(
        pairs=N,
        seed=SEED,
        record=8,
        solo=[x, y],
        wave_squares=bank,
        noise=v,
        mean_square=observed,
        interval=[lo, hi],
        hidden_fraction=hidden,
        modular_changes=intervals,
        forecast=forecast,
        held=targets,
    )


def read(*args):
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        return float(f"{x:.12g}") if isinstance(x, float) else x

    return clean(attempt(*args))
