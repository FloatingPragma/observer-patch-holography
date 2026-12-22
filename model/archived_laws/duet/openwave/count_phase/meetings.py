"""Compare simultaneous replies without a global ordering or an input metric."""

import numpy as np
from scipy.stats import beta

from . import records


def neighbors(rows):
    pairs = [set() for _ in range(20)]
    for kind, _, _, homes, *_ in rows:
        if kind == "load":
            a, b = homes
            pairs[a].add(b)
            pairs[b].add(a)
    if any(len(partners) != 3 for partners in pairs):
        raise ValueError("Incomplete pairing records")
    return pairs


def split(rows, start):
    pairs = neighbors(rows)
    faces = {}
    totals = records.local(reversed(rows), start, faces)
    counts = np.zeros((3, 2), dtype=np.int64)
    for seen in faces.values():
        members = {h for h, _, _ in seen}
        if len(members) != 5 or any(len(members & pairs[h]) != 2 for h in members):
            raise ValueError("Invalid five-home record")
        holders = [h for h, held, _ in seen if held]
        if holders:
            (source,) = holders
            for h, held, ready in seen:
                j = 0 if held else 1 if h in pairs[source] else 2
                counts[j] += (ready, 1)
    return totals, counts


def compare():
    full, groups = [], []
    for path in records.FREE:
        for rows, start in zip(records.archived(path), (0, 13, 5, 19), strict=True):
            totals, counts = split(rows, start)
            full.append(totals)
            groups.append(counts)
    hits, n = np.sum(groups, axis=0).T
    rate = hits / n
    # Three simultaneous two-sided intervals conditional on the reserve
    # record and the offered questions. Two empty classes have equal size.
    lo = beta.ppf(0.01 / 6, hits, n - hits + 1)
    hi = beta.isf(0.01 / 6, hits + 1, n - hits)

    def ratios(a, b):
        return [float(a[1] / b[2]), float(2 * a[0] / (b[1] + b[2]))]

    return records.scale(full), dict(
        groups=np.array(groups).tolist(),
        rates=rate.tolist(),
        ratios=ratios(rate, rate),
        lower=ratios(lo, hi),
        upper=ratios(hi, lo),
    )
