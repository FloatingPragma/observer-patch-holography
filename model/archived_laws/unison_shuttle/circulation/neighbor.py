"""Select by the other parity, then test the same corners in a single L3 delivery."""

import json
from math import ceil
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from .. import records
from . import larger, slope, volume

ALPHA = 0.01 / (48 * 3)
VAR = 97 / 300


def limits(y):
    n, width = y.shape
    square = slope.power(y, VAR, True, ALPHA)
    total = float(y.sum())
    error = norm.isf(ALPHA) * np.sqrt(VAR * y.size)

    def bound(direction):
        signed = direction * total - error
        count = max(0, ceil(signed), ceil((square + signed) / 2))
        return dict(count=count, paired=max(0, ceil((count - n) / (width - 1))))

    return dict(
        mean=total / y.size,
        error=error / y.size,
        second=square / y.size,
        negative=bound(-1),
        positive=bound(1),
    )


def order(k, t, radius):
    if radius not in (1, 5) or min(t) < radius or max(t) >= len(k) - radius:
        raise ValueError("invalid neighbors")
    keys = sum(k[t + j] + k[t - j] for j in range(1, radius + 1, 2))
    return np.argsort(keys, axis=1, kind="stable")


def samples(rate):
    if rate.shape != (4388, 642, 4):
        raise ValueError("unexpected detector shape")
    k = rate[:, :, 0] * (2 / 15) + rate[:, :, 2] * (3 / 10)
    yield dict(tail="all", labels=len(k), width=k.shape[1]), k
    for start in (6, 7):
        t = np.arange(start - 1, len(k) - 5, 2)
        for radius in (1, 5):
            ranking = order(k, t, radius)
            for width in (16, 64, 160):
                for tail in ("low", "high"):
                    index = ranking[:, :width] if tail == "low" else ranking[:, -width:]
                    for shift in (0, 321):
                        y = k[t[:, None], (index + shift) % k.shape[1]]
                        yield (
                            dict(
                                start=start,
                                labels=len(t),
                                radius=radius,
                                width=width,
                                tail=tail,
                                shift=shift,
                            ),
                            y,
                        )


def compare(rate):
    return [
        dict(**keys, **limits(y)) for keys, y in samples(rate) if keys["tail"] != "all"
    ]


def delivered(root):
    manifest = root / "manifest.json"
    stored = larger.HERE / "level3"
    for f in (manifest, root / "receipts.json"):
        if f.read_bytes() != (stored / f.name).read_bytes():
            raise ValueError("different L3")
    row = json.loads(manifest.read_bytes())["cases"][larger.KEY]
    info, tape = volume.inbox(larger.KEY, row, root)
    if "seed" in info:
        raise ValueError("expected delivered records")
    return info, tape, records.booking.digest(manifest)


def run(root):
    _, tape, digest = delivered(root)
    return dict(
        manifest=digest,
        plan=records.booking.digest(larger.HERE / "NEIGHBOR_PLAN.md"),
        alpha=ALPHA,
        results=compare(tape["rate"]),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
