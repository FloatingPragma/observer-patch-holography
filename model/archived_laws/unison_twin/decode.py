"""Decode clock signs without using a path, a report number or a predicted duration."""

import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import betaincinv

RATE = np.pi / 6 * np.array([1.0, (3 + np.sqrt(5.0)) / 2])
# 5 comparisons with two clocks, 8 with three. Two frequencies, two settings.
TESTS = (5 * 2 + 8 * 3) * 4


def limits(total, n):
    """Two-sided exact binomial inversion on sign sums. One family at 99%."""
    s = np.asarray(total)
    if n <= 0 or not np.isin(s, np.arange(-n, n + 1, 2)).all():
        raise ValueError("invalid sign sum")
    k = (s + n) // 2
    tail = 0.01 / (2 * TESTS)
    lo = np.where(k == 0, 0, betaincinv(np.maximum(1, k), n - k + 1, tail))
    hi = np.where(k == n, 1, betaincinv(k + 1, np.maximum(1, n - k), 1 - tail))
    if not np.all(np.isfinite([lo, hi])):
        raise ArithmeticError("nonfinite limits")
    return 2 * lo - 1, 2 * hi - 1


def decode(x, y, n, *, end=14, start=0):
    """Keep entire bins if the true mean could lie inside the sign rectangle."""
    if not (0 <= start < end) or x is None or y is None:
        raise ValueError("window")
    lo, hi = limits([x, y], n)
    if lo.shape not in ((2, 4), (2, 6)):
        raise ValueError("clock channels")
    edges = np.linspace(start, end, 1 + int(np.ceil((end - start) * 4096)))
    mid = (edges[1:] + edges[:-1]) / 2
    out = []
    for j in range(0, lo.shape[-1], 2):
        speed = RATE * (2 if j == 2 else 1)
        pad = (edges[1] - edges[0]) * speed / 2 + 1.0e-10
        phase = mid[:, None, None] * speed
        mean = np.concatenate([np.cos(phase), np.sin(phase)], axis=1)
        ok = np.all(
            (mean >= lo[:, j : j + 2] - pad) & (mean <= hi[:, j : j + 2] + pad), axis=(1, 2)
        )
        cuts = np.flatnonzero(np.diff(np.r_[False, ok, False])).reshape(-1, 2)
        out.append(edges[cuts].tolist())
    return out


def evaluate(manifest):
    rows = manifest["results"]
    out = {}
    for key in manifest["forecasts"]:
        x, y = [rows[key + "-" + basis] for basis in "xy"]
        sizes = [manifest["bookings"][key + "-" + basis][1] for basis in "xy"]
        if sizes[0] != sizes[1]:
            raise ValueError("incomplete pair")
        out[key] = decode(x, y, sizes[0])
    if sum(4 * len(v) for v in out.values()) != TESTS:
        raise ValueError("wrong family")
    return out


if __name__ == "__main__":
    print("Unison Twin. The final law remains open.")
    manifest = json.loads(Path(sys.argv[1]).read_text())
    print(json.dumps(evaluate(manifest)))
