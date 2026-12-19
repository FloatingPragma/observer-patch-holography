"""Compare a common effective source radius in two time blocks."""

from hashlib import sha256
import json

import numpy as np
from scipy.stats import norm

from . import moment
from .survey import HERE, SEEDS, load

Z = float(norm.isf(0.01 / 80))


def gain(design, target, cov):
    x = moment.centered(design)
    weights = np.linalg.solve(cov, x.T).T
    info = float(np.sum(weights * x))
    if not info > 0:
        raise ValueError("no angular variation")
    slope = float(np.sum(weights * target) / info)
    se = 1 / np.sqrt(info)
    return dict(
        gain=slope,
        se=float(se),
        interval=[float(slope - Z * se), float(slope + Z * se)],
    )


def interval(early, late):
    # R_l/R_e = (g2_l * g1_e) / (g2_e * g1_l), all four means positive.
    numerator = (late[1]["interval"], early[0]["interval"])
    denominator = (early[1]["interval"], late[0]["interval"])
    if any(x[1] <= 0 for x in numerator + denominator):
        return []

    def product(pair, k):
        return max(0.0, pair[0][k]) * max(0.0, pair[1][k])

    lower = product(numerator, 0) / product(denominator, 1)
    minimum = product(denominator, 0)
    return [lower, product(numerator, 1) / minimum if minimum else None]


def compare(q, basis, cov, y, rows):
    n = len(rows) // 2
    results = {}
    for key, subset in (("early", rows[:n]), ("late", rows[-n:])):
        results[key] = [
            gain(q[subset] @ basis[:, c], y[subset, c], cov[c, c])
            for c in (slice(3), slice(3, None))
        ]
    return dict(count=n, ratio=interval(**results), **results)


def run():
    results = {}
    for seed in SEEDS:
        parent, q, _ = load(seed)
        data = moment.archived(seed)
        results[seed] = {
            key: compare(q, *data, rows)
            for key, rows in zip(("all", "pair"), moment.split(q, parent), strict=True)
        }
    return dict(
        plan=sha256((HERE / "SCALE_PLAN.md").read_bytes()).hexdigest(),
        moment=sha256((HERE / "moment.json").read_bytes()).hexdigest(),
        cutoff=Z,
        histories=results,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
