"""A capped product for simultaneous opposite directions on unknown labels."""

import json
from math import ceil
from pathlib import Path
import sys

import numpy as np

from .. import records
from . import larger, neighbor, sign

THRESHOLD = np.log(588 / 1e-6)


def compare(k):
    if k.shape[1] != 642:
        raise ValueError("expected L3")
    g = np.log1p(-0.025 * sign.observed(k + 1 / 500, 1, 0.6)).sum(axis=1)
    p = (k.sum(axis=1) - 1) / np.sqrt(642 * neighbor.VAR) - 0.5
    candidates = np.stack((g, p, np.ones_like(p)))
    score = candidates.min(axis=0).sum()
    counts = np.bincount(candidates.argmin(axis=0), minlength=3)
    # On the true set of nonmixed labels the uncapped product
    # has expectation at most one. Drop the most favourable labels
    # first to bound its log below for every possible set of that size.
    floor = np.r_[0.0, np.cumsum(np.sort(np.minimum(g, p)))][::-1]
    trimmed = int(np.flatnonzero(floor <= THRESHOLD)[0])
    return dict(
        score=float(score),
        trimmed_labels=trimmed,
        last_excluded=float(floor[trimmed - 1]) if trimmed else None,
        first_retained=float(floor[trimmed]),
        labels=max(0, ceil(score - THRESHOLD)),
        negative=int(counts[0]),
        positive=int(counts[1]),
        ceiling=int(counts[2]),
    )


def run(root):
    _, tape, manifest = neighbor.delivered(root)
    k = tape["rate"][:, :, 0] * (2 / 15) + tape["rate"][:, :, 2] * (3 / 10)
    return dict(
        manifest=manifest,
        plan=records.booking.digest(larger.HERE / "MIXED_PLAN.md"),
        threshold=THRESHOLD,
        reading=compare(k),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
