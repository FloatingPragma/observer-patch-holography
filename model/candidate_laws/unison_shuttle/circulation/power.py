"""Are there two directions of opposite sign in the same instantaneous potential?"""

import json
from math import ceil
from pathlib import Path
import sys

import numpy as np

from . import larger, neighbor, slope
from .. import records

ALPHA = 0.01 / 30


def panel(y):
    size, m = y.shape
    if m != 642:
        raise ValueError("expected L3")
    lower = slope.power(y, neighbor.VAR, True, ALPHA) / y.size
    upper = np.sqrt(slope.power(y.mean(1), neighbor.VAR / m, False, ALPHA) / size)
    fraction = max(0.0, (lower - upper - 2 / m) / (1 - 2 / m))
    return dict(second=lower, rms=upper, labels=ceil(size * fraction))


def compare(rate):
    k = rate[:, :, 0] * (2 / 15) + rate[:, :, 2] * (3 / 10)
    if k.shape != (4388, 642):
        raise ValueError("unexpected shape")
    rows = []
    for parts in (1, 2, 4, 8):
        for i in range(parts):
            a, b = len(k) * i // parts, len(k) * (i + 1) // parts
            rows.append(dict(parts=parts, first=a + 1, last=b, **panel(k[a:b])))
    return rows


def run(root):
    _, tape, manifest = neighbor.delivered(root)
    return dict(
        manifest=manifest,
        plan=records.booking.digest(larger.HERE / "POWER_PLAN.md"),
        alpha=ALPHA,
        results=compare(tape["rate"]),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
