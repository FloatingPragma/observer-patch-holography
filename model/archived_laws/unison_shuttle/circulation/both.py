"""Lower limit on distinct labels with both signs of the potential Hessian."""

from math import ceil
from pathlib import Path
import json
import sys

import numpy as np
from scipy.stats import norm

from . import larger, neighbor, sign
from .. import records


def restricted(y, certain, frequency):
    if len(y) != len(certain):
        raise ValueError("different times")
    bet = 0.025
    H = sign.observed(y + 1 / 500, frequency, 0.6)
    logs = np.log1p(-bet * H).sum(axis=1)
    score = np.where(certain, logs, np.minimum(logs, 0)).sum()
    lower = max(0, ceil((score - np.log(3 / 0.005)) / np.log1p(2 * bet)))
    return dict(
        guaranteed=float(score),
        full=float(logs.sum()),
        count=lower,
        labels=ceil(lower / y.shape[1]),
    )


def compare(rate):
    k = rate[:, :, 0] * (2 / 15) + rate[:, :, 2] * (3 / 10)
    error = norm.isf(0.005 / len(k)) * np.sqrt(k.shape[1] * neighbor.VAR)
    lower = k.sum(axis=1) - error
    certain = lower > 1
    rows = dict(
        certified=int(certain.sum()),
        sum_error=error,
        minimum_lower=float(lower.min()),
        all=restricted(k, certain, 1),
    )
    for t in (5, 6):
        indices = np.arange(t, len(k) - 5, 2)
        cols = neighbor.order(k, indices, 1)[:, :16]
        y = k[indices[:, None], cols]
        rows["even" if t == 5 else "odd"] = restricted(y, certain[indices], 1.5)
    return rows


def run(root):
    _, tape, manifest = neighbor.delivered(root)
    return dict(
        manifest=manifest,
        plan=records.booking.digest(larger.HERE / "BOTH_PLAN.md"),
        reading=compare(tape["rate"]),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
