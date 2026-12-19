"""A bound on every binary sign test for flight along the wall versus a flat chord."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import isqrt
import json
from pathlib import Path
from flint import arb, ctx
import numpy as np

from ...unison_loom import reader
from .. import clock_trial
from ..causal_clock import records
from ..dipole_clock import pair
from ..wall_balance import power
from . import replication, timing

UNIT = 10**9


def ceiling(x):
    """Round a positive rational square root strictly upward to a billionth."""
    return 1 + isqrt(x.numerator * UNIT**2 // x.denominator)


def geometry(info):
    grid = reader.layout(info)
    with ctx.workprec(192):
        dot = pair.exact(info["faces"])
        limit = (arb(186) / 1000).cos()
        for a, b in grid.pair:
            if not limit < dot(int(a), int(b)) < arb(1):
                raise ValueError("uncertified arc length")
    return grid.pair, info["faces"]


def difference2(layers):
    # d^2 - 4 sin^2(d/2) <= d^4/12 and both durations exceed the arc lower bound.
    d, v = Fraction(186, 1000), Fraction(537, 100)
    floor2 = Fraction(1, layers**2) - (d / v) ** 2
    if floor2 <= 0:
        raise ValueError("not timelike")
    return (d**4 / (24 * v * v)) ** 2 / floor2


def counts(info, signs, edges):
    grid = reader.layout(info)
    pairs, faces = edges
    if faces != info["faces"]:
        raise ValueError("different station chart")
    np.testing.assert_array_equal(pairs, grid.pair)
    table = records.words(info, grid)
    changes = table[:, :, 0] != table[:, :, 2]
    swap = changes & ((table[:, :, 0] + table[:, :, 1]) % 2 == 1)
    T = len(table)
    if signs.shape != (T, grid.n, 2):
        raise ValueError("active mask length")
    hops = np.zeros((T, grid.n), int)
    ask = np.zeros_like(hops, dtype=bool)
    for ids in grid.visits:
        a, b = grid.pair[ids].T
        ask[:, a] |= changes[:, ids]
        ask[:, b] |= changes[:, ids]
        moved = swap[:, ids]
        left = hops[:, a].copy()
        right = hops[:, b].copy()
        hops[:, a] = np.where(moved, 1 + right, left)
        hops[:, b] = np.where(moved, 1 + left, right)
    np.testing.assert_array_equal(ask, signs[:, :, 0] != 0)
    np.testing.assert_array_equal(ask, signs[:, :, 1] != 0)
    if hops[~ask].any() or hops.sum() != 2 * int(swap.sum()):
        raise ArithmeticError("lost moving hand")

    def record(n):
        h = hops[:n][ask[:n]]
        return dict(
            writes=min(n, T),
            signs=len(h),
            moves=int(h.sum()),
            squares=int(h @ h),
            histogram=np.bincount(h).tolist(),
        )

    return dict(layers=len(grid.visits), prefix=record(timing.WIDTH), active=record(T))


def case(args):
    edges, task = args
    key, books, info, _, signs, _ = replication.deliveries(task)
    return key, books, counts(info, signs, edges)


def summarize(rows):
    aggregate = {}
    for tag in ("prefix", "active"):
        totals = Counter()
        for x in rows.values():
            totals[x["layers"]] += x[tag]["squares"]
        sq = sum(n * difference2(k) for k, n in totals.items())
        spans = [Fraction(14, 10), Fraction(53, 100)]
        aggregate[tag] = dict(
            squares=sum(totals.values()),
            layers=dict(sorted(totals.items())),
            writes=sum(x[tag]["writes"] for x in rows.values()),
            signs=sum(x[tag]["signs"] for x in rows.values()),
            moves=sum(x[tag]["moves"] for x in rows.values()),
            tv_billionths=[ceiling(sq * (span / 2) ** 2) for span in spans],
        )
    return aggregate


def run(root, workers):
    fresh = {}
    edges = None
    pins = [power.FRESH, power.LOOM]
    for key, info, tape, *_ in power.receipts("fresh"):
        if edges is None:
            edges = geometry(info)
        data = []
        for arm, pin in zip(timing.ARMS, pins, strict=True):
            base = power.HERE / "fresh" / arm
            data.append(clock_trial.read(base, key, power.manifest(base, pin)[key])[2])
        fresh[key] = counts(info, np.stack(data, axis=-1), edges)
    with ProcessPoolExecutor(workers) as pool:
        batch = [(edges, t) for t in replication.tasks(root)]
        entries = {k: (b, r) for k, b, r in pool.map(case, batch)}
    result = replication.combine(entries, summarize)
    del result["cut"]
    result["pins"]["fresh"] = pins
    result["panels"]["fresh"] = dict(cases=fresh, pool=summarize(fresh))
    rows = {k: r for d in result["panels"].values() for k, r in d["cases"].items()}
    result["pool"] = summarize(rows)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    data = run(args.root, args.workers)
    (timing.HERE / "depth.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(data["pool"])
