"""Volumes of comparisons in active commitment intervals. All scores are rational."""

from fractions import Fraction
import json

import numpy as np
from scipy.sparse.csgraph import shortest_path
from . import certificate as c


class Comparisons:
    def __init__(self, parents):
        n = len(parents)
        adjacency = np.zeros((n, n), dtype=bool)
        adjacency[parents, np.arange(n)[:, None]] = True
        d = shortest_path(adjacency, unweighted=True)
        if not np.all(np.isfinite(d)) or not np.array_equal(d, d.T):
            raise ValueError("need connected reciprocal imports")
        self.d = d.astype(np.int64)
        self.tip = np.maximum(self.d, 1)
        # One denominator per ordered pair of distinct homes. It is
        # determined before the region is chosen.
        self.x, self.y = np.nonzero(self.d)
        self.lag = self.d[self.x, self.y]
        self.shell = np.array([np.bincount(row)[row] for row in self.d])[self.x, self.y]

    def count(self, i, j, k):
        slots = np.maximum(k + 1 - self.tip[i] - self.tip[:, j], 0)
        local = int((slots * (slots - 1) // 2).sum())
        # For x to y the first arrival must fit after the lower
        # tip and before the upper tip. Count possible send labels.
        cost = self.tip[i, self.x] + self.lag + self.tip[self.y, j]
        ok = cost <= k
        bins = np.bincount(
            self.shell[ok] * (k + 1) + cost[ok],
            minlength=(self.shell.max() + 1) * (k + 1),
        )
        by_size = bins.reshape(-1, k + 1) @ np.arange(k + 1, 0, -1)
        front = sum(
            (Fraction(int(v), s) for s, v in enumerate(by_size) if v), Fraction()
        )
        return Fraction(local), front


def score(values, target):
    ratios = [v / target for v in values]
    return dict(
        total=len(values),
        pass_count=sum(6 * abs(r - 1) <= 1 for r in ratios),
        minimum=str(min(ratios)),
        maximum=str(max(ratios)),
    )


def evaluate(parents):
    table = Comparisons(parents)
    lengths = (8, 16, 24, 32)
    rest = {k: [table.count(i, i, k) for i in range(len(parents))] for k in lengths}
    moving = {
        d: [table.count(0, j, 16) for j in np.flatnonzero(table.d[0] == d)]
        for d in (4, 8, 12, 15)
    }
    result = {}
    for col, name in enumerate(("local", "front")):
        anchors = [v[col] / Fraction(k, 8) ** 4 for k in lengths[:2] for v in rest[k]]
        scale = (min(anchors) + max(anchors)) / 2
        stationary = {
            str(k): score([v[col] for v in rest[k]], scale * Fraction(k, 8) ** 4)
            for k in lengths
        }
        base = rest[16][0][col]
        displaced = {
            str(d): score([v[col] for v in row], base * (1 - Fraction(d, 16) ** 2) ** 2)
            for d, row in moving.items()
        }
        result[name] = dict(
            scale=str(scale),
            reference=str(base),
            stationary=stationary,
            displaced=displaced,
        )
    return result


def report():
    parents, records = c.deliveries()
    if records != {
        k: v
        for k, v in json.loads((c.HERE / "measured.json").read_bytes()).items()
        if k != "certificate"
    }:
        raise ValueError("unverified panel")
    return evaluate(parents)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
