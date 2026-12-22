"""A calibrated alternative to the gradient-only forecast at tied outlets."""

from hashlib import sha256
import json

import numpy as np
from scipy.special import log_expit, logsumexp
from scipy.stats import norm

from . import exit
from .read import HERE, SEEDS

STRENGTHS = 2.0 ** -np.arange(8)


def load(seed):
    with np.load(HERE / (seed + "-exit.npz"), allow_pickle=False) as arc:
        d = dict(arc)
    pin = json.loads((HERE / "exits.json").read_bytes())["histories"][seed]
    if exit.digest(d) != pin["digest"]:
        raise ValueError("changed matched pairs")
    return d


def one(data, m):
    g = data["gradient"]
    y = data["next"]
    margin = np.abs(data["close"])
    assert np.all(m * data["close"] >= 0)
    assert np.all(margin[m != 0] > 0)
    average = (data["y"] + data["past"]) / 2
    w = m * margin / 3

    def likelihood(x):
        base = log_expit(w * g)
        differences = np.array(
            [
                float((log_expit(w * (g + strength * (x - g))) - base).sum())
                for strength in STRENGTHS
            ]
        )
        return dict(
            ratios=differences.tolist(),
            log_e=float(logsumexp(differences) - np.log(len(differences))),
        )

    def observed(use):
        weights = w[use]
        contrasts = y[use] - g[use]
        total = float(weights @ contrasts)
        # The gradient contribution is fixed under the same conditioning.
        gradient = float(weights @ g[use])
        se = float(np.sqrt(6 * (weights @ weights)))
        return dict(
            n=int(use.sum()),
            sum=total,
            se=se,
            z=total / se if se else None,
            gradient=gradient,
            tilt=total + gradient,
        )

    return dict(
        average=likelihood(average),
        combined=likelihood(average + data["kick"]),
        all=observed(m != 0),
        opposed=observed(m * g < 0),
    )


def run():
    results = {}
    for seed in SEEDS:
        data = load(seed)
        results[seed] = {
            name: one(data, data[key])
            for name, key in (("motion", "actual"), ("order", "winner"))
        }
    return dict(
        plan=sha256((HERE / "ODDS_PLAN.md").read_bytes()).hexdigest(),
        exits=sha256((HERE / "exits.json").read_bytes()).hexdigest(),
        strengths=STRENGTHS.tolist(),
        cutoffs=[
            dict(normal=float(norm.isf(0.01 / (2 * n))), log_e=float(np.log(n / 0.01)))
            for n in (40, 200)
        ],
        histories=results,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
