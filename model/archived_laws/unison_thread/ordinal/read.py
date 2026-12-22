"""Ordinal tests on complete Thread contact histories, without interpreting lags as lengths."""

import itertools
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from .. import run
from ..radial import order
from ...chime import sphere

HERE = Path(__file__).parent
ROOT = run.HERE / "phase"
KEY = "L3-1503001"
PAIRS = list(itertools.combinations(range(5), 2))
NAMES = ("out", "reply", "one_later")


def selection(info):
    """One central descendant for each base face. Five at each base corner."""
    if info["level"] != 3 or not np.array_equal(sphere.sphere(3), info["faces"]):
        raise ValueError("unrecognized face names")
    original = sphere.sphere(0)
    centers = (np.arange(len(original)) + 1) * 4**3 - 1
    groups = np.stack([np.flatnonzero((original == k).any(axis=1)) for k in range(12)])
    return centers, groups


def sweep(pair, orders, targets):
    """For each close compute the first target descendant and last target ancestor."""
    n = int(pair.max() + 1)
    times = len(orders)
    if times >= 30000:
        raise ValueError("history too long")
    out = np.empty((times + 1, n, len(targets)), dtype=np.int16)
    back = np.empty_like(out)
    for fwd, store in ((True, back), (False, out)):
        value = np.full((n, len(targets)), -1 if fwd else times + 1, dtype=np.int16)
        steps = range(times + 1) if fwd else range(times, -1, -1)
        op = np.maximum if fwd else np.minimum
        for t in steps:
            if t != steps.start:
                for ids in orders[t - 1] if fwd else reversed(orders[t]):
                    i, j = pair[ids].T
                    value[i] = value[j] = op(value[i], value[j])
            value[targets, np.arange(len(targets))] = t
            store[t] = value
    if np.any(np.diff(out, axis=0) < 0) or np.any(np.diff(back, axis=0) < 0):
        raise ValueError("nonmonotone frontier")
    return out, back


def replies(out, back, wait):
    """First close with target ancestor at least the proposed reply label."""
    times, n, k = out.shape
    ans = np.empty_like(out)
    for h in range(n):
        for j in range(k):
            ans[:, h, j] = np.searchsorted(back[:, h, j], out[:, h, j] + wait)
    if np.any(ans < np.minimum(times, out + wait)):
        raise ValueError("early reply")
    return ans


def fixed(info, targets):
    neighbors = np.asarray(info["neighbors"])
    graph = csr_matrix(
        (
            np.ones(neighbors.size),
            (np.repeat(np.arange(len(neighbors)), 3), neighbors.ravel()),
        )
    )
    return shortest_path(
        graph, indices=targets, unweighted=True, directed=False
    ).T.astype(np.int16)


def gaps(rows):
    """columns are five targets, output is one pair ID and a separation per row."""
    rank = np.argsort(rows, axis=-1, kind="stable")
    a, b, c = np.moveaxis(rank[..., :3], -1, 0)
    code = 5 * np.minimum(a, b) + np.maximum(a, b)
    ordered = np.take_along_axis(rows, rank, axis=-1)
    return code, ordered[..., 2] - ordered[..., 1], ordered[..., 1] - ordered[..., 0], a


def scores(rows):
    pair, gap, single_gap, first = gaps(rows)
    best = np.stack(
        [np.where(pair == i * 5 + j, gap, 0).max(axis=-1) for i, j in PAIRS], axis=-1
    )
    singles = np.stack(
        [np.where(first == i, single_gap, 0).max(axis=-1) for i in range(5)], axis=-1
    )
    return best, singles


def reversals(rows, valid, homes, targets):
    """Largest margin for opposite strict rankings on identical addresses."""
    depth = 0
    witness = None
    for i, j in PAIRS:
        delta = rows[:, :, i] - rows[:, :, j]
        left = np.where(valid, delta, 0).max(axis=0)
        right = np.where(valid, -delta, 0).max(axis=0)
        quality = np.minimum(left, right)
        h = int(quality.argmax())
        if quality[h] > depth:
            depth = int(quality[h])
            a = int(np.flatnonzero(valid[:, h] & (delta[:, h] == left[h]))[0])
            b = int(np.flatnonzero(valid[:, h] & (-delta[:, h] == right[h]))[0])
            witness = dict(
                source=int(homes[h]),
                targets=targets[[i, j]].tolist(),
                labels=[a + 1, b + 1],
                readings=rows[[a, b], h][:, [i, j]].tolist(),
            )
    return depth, witness


def analyze(table, centers, groups, stop):
    """At a common label and fixed corner, all witnesses use the same five targets."""
    if table.shape[0] != stop + 1:
        raise ValueError("missing time")
    overall = 0
    best = None
    switch = None
    histogram = {}
    maximum_pairs = 0
    reversal = 0
    complete = 0
    total = 0
    singles = 0
    per_group = []
    for k, group in enumerate(groups):
        targets = centers[group]
        homes = np.setdiff1d(np.arange(table.shape[1]), targets)
        rows = table[1:, homes][:, :, group]
        valid = (rows <= stop).all(axis=2)
        total += valid.size
        complete += int(valid.sum())
        a, b = scores(np.where(valid[:, :, None], rows, 0))
        singles += int(np.sum((b > 0).all(axis=1)))
        score = a.min(axis=1)
        optimum = int(score.max())
        when = int(score.argmax()) + 1
        candidates = int((a > 0).sum(axis=1).max())
        maximum_pairs = max(maximum_pairs, candidates)
        for g, n in zip(*np.unique(score, return_counts=True), strict=True):
            histogram[int(g)] = histogram.get(int(g), 0) + int(n)
        per_group.append(
            dict(
                corner=k,
                centers=targets.tolist(),
                largest_score=optimum,
                largest_pair_count=candidates,
                success_count=int(np.sum(score > 0)),
            )
        )
        if optimum and (
            optimum > overall or (optimum == overall and when < best["label"])
        ):
            overall = optimum
            values = rows[when - 1]
            code, gap, sing, first = gaps(values)
            active = valid[when - 1]
            pairs = []
            for i, j in PAIRS:
                h = int(np.where(active & (code == 5 * i + j), gap, 0).argmax())
                pairs.append(
                    dict(
                        pair=[i, j],
                        source=int(homes[h]),
                        readings=values[h].tolist(),
                        gap=int(gap[h]),
                    )
                )
            individual = []
            for i in range(5):
                h = int(np.where(active & (first == i), sing, 0).argmax())
                if active[h] and first[h] == i and sing[h] > 0:
                    individual.append(
                        dict(
                            target=i,
                            source=int(homes[h]),
                            readings=values[h].tolist(),
                            gap=int(sing[h]),
                        )
                    )
            best = dict(
                corner=k,
                label=when,
                centers=targets.tolist(),
                pairs=pairs,
                singletons=individual,
            )
        margin, row = reversals(rows, valid, homes, targets)
        if margin > reversal:
            reversal = margin
            switch = dict(corner=k, **row)
    return dict(
        rows=total,
        complete=complete,
        all_singles=singles,
        groups=per_group,
        score_counts={str(k): v for k, v in sorted(histogram.items())},
        maximum_pairs=maximum_pairs,
        score=overall,
        witness=best,
        reversal_margin=reversal,
        reversal=switch,
    )


def report():
    info, tape, _, seals = run.receive(KEY, 0, ROOT)
    centers, groups = selection(info)
    T = info["passes"]
    pair, orders = order.links(info, tape["lab"])
    out, back = sweep(pair, orders, centers)
    distance = fixed(info, centers)
    result = dict(
        key=KEY,
        manifest=run.booking.digest(ROOT / "manifest.json"),
        plan=run.booking.digest(HERE / "PLAN.md"),
        seals=seals,
        tables={},
        control={},
    )
    for name in NAMES:
        data = out if name == "out" else replies(out, back, int(name == "one_later"))
        result["tables"][name] = analyze(data, centers, groups, T)
        static = (1 if name == "out" else 2) * distance + int(name == "one_later")
        reference = static[None, :, :] + np.arange(T + 1, dtype=np.int16)[:, None, None]
        control = analyze(reference, centers, groups, T)
        result["control"][name] = {
            k: v
            for k, v in control.items()
            if k not in ("groups", "witness", "reversal")
        }
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
