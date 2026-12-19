"""Vary the minimum strength using only readings before the guiding close."""

from hashlib import sha256
import json
import numpy as np
from scipy.special import logsumexp

from . import odds
from .read import HERE, SEEDS

STAKES = np.array([1 / 32, 1 / 16, 1 / 8, 1 / 4, 1 / 2, 3 / 4, 7 / 8, 15 / 16])


def assess(x, g, y):
    against = np.sign(x) * g < -1e-8
    rows = []
    scores = []
    for k in range(6):
        use = against & (np.abs(x) >= k * np.sqrt(6))
        z = np.sign(x[use]) * y[use]
        h = int(np.count_nonzero(z > 0))
        m = int(np.count_nonzero(z < 0))
        rows.append(dict(k=k, n=len(z), hits=h, misses=m))
        scores.extend(h * np.log1p(STAKES) + m * np.log1p(-STAKES))
    return dict(log_e=float(logsumexp(scores) - np.log(len(scores))), counts=rows)


def score(d):
    average = (d["past"] + d["y"]) / 2
    forecasts = dict(incoming=d["y"], average=average, combined=average + d["kick"])
    return {
        name: {key: assess(x, d["gradient"], d[key]) for key in ("actual", "winner")}
        for name, x in forecasts.items()
    }


def run():
    return dict(
        plan=sha256((HERE / "WEIGHT_PLAN.md").read_bytes()).hexdigest(),
        exits=sha256((HERE / "exits.json").read_bytes()).hexdigest(),
        cutoff=float(np.log(3000)),
        strict=float(np.log(1e6)),
        histories={seed: score(odds.load(seed)) for seed in SEEDS},
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
