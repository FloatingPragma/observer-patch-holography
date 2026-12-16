"""Conditional entropy budgets for one fixed instrument per launch."""

import json
from math import sqrt
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import exterior_pair as pair

OUT = Path(__file__).with_suffix(".json")


def required(loss):
    """Inverse of the maximum conditional Shannon loss for the mixture pair."""
    if loss <= 0:
        return arb(1)
    a = arb(2048) / 4095
    c = 1 - a
    u = loss.exp()
    return 1 + (u - 1) / c * ((u / a).log() * a / c).exp()


def thresholds(gain):
    with ctx.workprec(128):
        sizes = {}
        for label, error in (("ideal", 0), ("rounded", arb(461) / 100000)):
            size = required(gain - error)
            k = int(float(size)) + 1
            assert k - 1 < size < k
            sizes[label] = dict(minimum=k, continuous=float(size))
        return sizes


def sector_reader(k):
    """An abstract K-letter apparatus. Sector access and splitting are supplied."""
    t = pair.LOW
    x = np.full(k, (1 - 1 / sqrt(k)) / (k - 1))
    x[0] = 1 / sqrt(k)
    plus = np.zeros(k)
    plus[0] = 1
    minus = (x - t * plus) / (1 - t)
    assert minus.min() >= 0 and abs(minus.sum() - 1) < 1e-12
    y = (plus + minus) / 2
    return float(y @ np.log(y) - x @ np.log(x))


def histories(d):
    """The six local letters of the existing panel, without its second copy."""
    lo, hi = [pair.arm(d, t) for t in (pair.LOW, pair.HIGH)]
    rows = {}
    for site in (1, 2, 5, 6):
        e = pair.src.histories(site, pair.src.READS)
        p = np.array([np.einsum("aij,ji->a", e, rho).real for rho in (lo, hi)])
        totals = p.reshape(2, 2, -1).sum(axis=2)
        assert np.max(abs(totals[0] - totals[1])) < 1e-12
        support = np.trace(e, axis1=1, axis2=2).real > 0
        assert np.array_equal(p > 0, np.tile(support, (2, 1)))
        x, y = p[:, support]
        rows[site] = dict(
            extensions=support.reshape(2, -1).sum(axis=1).tolist(),
            loss=round(float(y @ np.log(y) - x @ np.log(x)), 12),
        )
    return rows


def report():
    results = {}
    for name, d in pair.differences().items():
        gain, _ = pair.bounds(d)
        sizes = thresholds(gain)
        k = sizes["ideal"]["minimum"]
        results[name] = dict(
            thresholds=sizes, sector_loss=sector_reader(k), holders=histories(d)
        )
    return dict(
        inputs="exterior_pair.json",
        additional_letters=list(pair.src.READS[1:]),
        results=results,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
