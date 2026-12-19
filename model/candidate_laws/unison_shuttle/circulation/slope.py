"""Bound the conditional loop stiffness from its real channels alone."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2, norm

from . import compact, larger, sources, volume
from .. import records
from ..rest import one

HERE = volume.HERE
ALPHA = 0.01 / (5 * 42)


def power(y, variance, lower, alpha=ALPHA):
    """One-sided confidence endpoint for the squared norm of the unknown means."""
    obs = float(np.sum(y * y) / variance)
    goal = 1 - alpha if lower else alpha

    def gap(noncentral):
        return ncx2.cdf(obs, y.size, noncentral) - goal

    if gap(0) <= 0:
        return 0.0
    high = max(obs, 1)
    while gap(high) > 0:
        high *= 2
    return variance * brentq(gap, 0, high)


def profile(k, variance):
    x = k - k.mean(axis=0)
    x -= x.mean(axis=1, keepdims=True)
    small, large = sorted(n - 1 for n in k.shape)
    spectrum = np.linalg.svd(x, compute_uv=False)[:small] ** 2 / variance
    score = np.cumsum(spectrum[::-1])[::-1]
    degrees = large * np.arange(small, 0, -1)
    tail = chi2.sf(score, degrees)
    accepted = np.flatnonzero(tail >= 0.01 / 42)
    rank = int(accepted[0]) if len(accepted) else small
    return dict(
        lower=rank,
        additive=float(tail[0]),
        single_product=float(tail[1]),
        chi2=score[: rank + 1].tolist(),
        df=degrees[: rank + 1].tolist(),
    )


def estimate(rate):
    T, m, _ = rate.shape
    n = T * m
    k = rate[:, :, 0] * (2 / 15) + rate[:, :, 2] * (3 / 10)
    variance = 3 * ((2 / 15) ** 2 + (3 / 10) ** 2)
    mean = k.mean()
    width = norm.isf(ALPHA) * np.sqrt(variance / n)
    square = power(k, variance, True) / n
    neg = max(0.0, (square - mean - width) / 2)
    pos = max(0.0, (square + mean - width) / 2)
    return dict(
        writes=T,
        profile=profile(k, variance),
        corners=m,
        mean=[mean - width, mean + width],
        second_lower=square,
        negative_fraction=neg,
        positive_fraction=pos,
        same_write_negative=bool(neg * m > 1),
        same_write_positive=bool(pos * m > 1),
        triplet_upper=power(rate[:, :, :2], 3, False) / n,
        doublet_upper=power(rate[:, :, 2:], 3, False) / n,
    )


def run(large=None):
    rows = {}
    for root, pin in [
        (HERE / "fresh", sources.FRESH),
        (HERE.parent / "repeat" / "sample", compact.REPEAT),
    ]:
        manifest = root / "manifest.json"
        if records.booking.digest(manifest) != pin:
            raise ValueError("changed input")
        for key, row in json.loads(manifest.read_bytes())["cases"].items():
            rows[key] = estimate(volume.inbox(key, row, root)[1]["rate"])
    rows[one.KEY] = estimate(one.load(one.KEY, 0)[1]["rate"])
    if large is not None:
        manifest = large / "manifest.json"
        report = json.loads((HERE / "joint.json").read_bytes())
        if report["manifest"] != records.booking.digest(manifest):
            raise ValueError("different L3")
        row = json.loads(manifest.read_bytes())["cases"][larger.KEY]
        rows[larger.KEY] = estimate(volume.inbox(larger.KEY, row, large)[1]["rate"])
    return dict(alpha=ALPHA, cases=rows)


if __name__ == "__main__":
    print(
        json.dumps(
            run(Path(sys.argv[1]) if len(sys.argv) > 1 else None),
            indent=1,
            allow_nan=False,
        )
    )
