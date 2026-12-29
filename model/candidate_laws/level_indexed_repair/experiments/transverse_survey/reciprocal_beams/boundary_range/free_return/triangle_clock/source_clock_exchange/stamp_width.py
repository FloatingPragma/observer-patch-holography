"""Minimum common timestamp window for the positive order carried by two front records."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

optimal_width = run_path(str(Path(__file__).resolve().parents[1] / "affine.py"))[
    "optimal_width"
]


def fit(native, segment=None):
    lo = native["limits"][0 if segment is None else segment - 1]
    hi = native["limits"][-1 if segment is None else segment]
    edges = [{}, {}]
    peer = {}
    for h in (0, 1):
        for j in range(lo[h] + 1, hi[h] + 1):
            k = native["fronts"][h][j - native["limits"][0][h] - 1]
            if lo[1 - h] < k <= hi[1 - h]:
                pair = (k, j) if h == 1 else (j, k)
                edges[1 - h][pair] = list(pair)
                peer[h, j] = (1 - h, k)
    fit = optimal_width(*edges)
    rate = Q(fit["rateFraction"])
    units = (rate, 1 - rate)
    origin = (Q(fit["normalizedOffset"]), Q(0))
    width = Q(fit["infimumWidth"])

    # At the weak optimum, maximum of predecessors' box starts is a date
    # inside the box. Every earlier comparable remote event lies at or
    # before the highest carried remote credit. Increasing width by eps
    # allows every causal relation to be made strict.
    def earliest(event):
        h, j = event
        return origin[h] + units[h] * j

    eps = Q(1, 1000)
    rank_step = eps * min(units) / (sum(hi) - sum(lo) + 1)
    dates = {}
    for h in (0, 1):
        for j in range(lo[h] + 1, hi[h] + 1):
            event = (h, j)
            other = peer.get(event)
            first = earliest(event)
            if other:
                first = max(first, earliest(other))
            assert first <= earliest(event) + units[h] * width
            rank = (j - lo[h]) + (other[1] - lo[1 - h] if other else 0)
            dates[event] = first + rank * rank_step
            assert (
                earliest(event)
                < dates[event]
                < earliest(event) + units[h] * (width + eps)
            )
    for (h, j), date in dates.items():
        if j > lo[h] + 1:
            assert dates[h, j - 1] < date
        if (h, j) in peer:
            assert dates[peer[h, j]] < date
    return fit
