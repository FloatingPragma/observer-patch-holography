"""Ball arithmetic likelihood enclosure and a reciprocal flight error bound."""

from collections import Counter
from functools import lru_cache
import json

from flint import acb, arb, ctx
import numpy as np

from . import drift

GRID = 10000
UNIT = 10**8
BITS = 112


def fringe(h, u):
    ratio = (3 + arb(5).sqrt()) / 2
    w = 1 / (1 + ratio)
    phase = acb(0, -arb.pi() * u / 6)
    c = acb(0, -1) if h % 2 else 1
    return abs(w + (1 - w) * phase.exp() + c * (phase * ratio).exp()) ** 2 / 4


def lower(value):
    return int((value * UNIT).lower().floor().unique_fmpz())


def angle_budget(n):
    # grid-independent upper bound on the sum of the absolute pulse angles
    return 3 * n * arb(1001) / 10**10


def check_band(view, rows):
    # Compare delivered binary numbers exactly using their common denominator.
    for key, pair in rows.items():
        with np.load(view / (key + ".npz")) as f:
            for r in pair:
                name = str(r["home"])
                lo = f[name + "_lo"][: r["n"], 2]
                hi = f[name + "_hi"][: r["n"], 2]
                # Each binary64 value is exactly representable with denominator
                # 2**1074. Faster, use an exact power-of-two denominator per pair.
                for x, y in zip(lo.flat, hi.flat, strict=True):
                    a, b = float(x).as_integer_ratio()
                    c, d = float(y).as_integer_ratio()
                    if ((a * d - b * c) * 10**10) ** 2 > 12 * (1001 * b * d) ** 2:
                        raise ValueError("outside the analytic pulse bound")


def limits(p):
    lo = p.lower()
    hi = p.upper()
    if not lo > 0 or not hi < 1:
        raise ValueError("ordinary probability")
    return lo, hi


@lru_cache(None)
def contribution(h, n):
    # A sign-specific lower bound on log(p_observed at ordinary /
    # p_observed at rival). The same bound works throughout a grid cell.
    with ctx.workprec(BITS):
        budget = angle_budget(n) + arb(1) / UNIT
        low, high = limits(fringe(h, arb(n)))
        pos = (low - budget).log()
        neg = (1 - high - budget).log()
        pad = budget + arb(3) / (2 * GRID)
        result = np.empty((2 * GRID, 2), dtype=np.int64)
        for i in range(2 * GRID):
            u = n - 1 + arb(2 * i + 1) / (2 * GRID)
            v = fringe(h, u)
            # Values above 1 for the denominator only weaken the lower bound.
            result[i, 0] = lower(neg - (1 - v + pad).log())
            result[i, 1] = lower(pos - (v + pad).log())
    return result


def evidence(group):
    counts = Counter((r["home"], r["n"], int(r["sign"] > 0)) for r in group)
    return sum(m * contribution(h, n)[:, y] for (h, n, y), m in counts.items())


def spans(left, right, limit):
    """Extreme right minus left offsets over the entire retained rectangle grid."""
    order = np.argsort(right)
    count = np.searchsorted(right[order], limit - left, side="right")
    keep = np.flatnonzero(count)
    if not len(keep):
        raise ValueError("empty outer set")
    rank = count[keep] - 1
    minimum = np.minimum.accumulate(order)[rank]
    maximum = np.maximum.accumulate(order)[rank]
    return int(min(minimum - keep) - 1), int(max(maximum - keep) + 1), int(count.sum())


def report(view=drift.run.VIEW):
    rows = dict(drift.trials(view))
    check_band(view, rows)
    a, b = [evidence([r[j] for r in rows.values()]) for j in (0, 1)]
    with ctx.workprec(BITS):
        limit = -lower(-arb(1000).log())
    lo, hi, size = spans(a, b, limit)
    return dict(
        manifest=drift.run.s.digest(view / "manifest.json"),
        bits=BITS,
        grid=GRID,
        log_units=UNIT,
        threshold_ceil=limit,
        cells=len(a) * len(b),
        retained=size,
        relative_ticks_over_grid=[lo, hi],
        min_directional_error_over_8grid=max(0, GRID - hi),
        reciprocal_lower_log_units=int((a[:GRID] + b[GRID:]).min()),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
