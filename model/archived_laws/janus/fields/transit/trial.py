"""Forecast the withheld sides and check first arrivals using delivered prefixes."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from random import Random
import sys

import numpy as np

from . import reader
from .experiment import release


def blind_panel(sources, reports, side):
    n = sources.shape[1]//3
    x = sources[side::2, :, side]

    def bins():
        for h, row in enumerate(reports[:n//2]):
            shuffle = list(range(row.shape[1]))
            Random(f"transit/{n}/{side}/{h}").shuffle(shuffle)
            yield row[side::2, :, :, side][:, shuffle, :]

    return reader.decode(x, bins())


def identify(tags, receipts):
    """Match the terminal page by its signs across the reserved launches only."""
    identity = {slot.tobytes(): i for i, slot in enumerate(tags.transpose(1, 0, 2))}
    width = tags.shape[1]
    if len(identity) != width:
        raise ValueError("Tied terminal tags")
    holders = [None]*width
    for j, prefixes in enumerate(zip(*receipts, strict=True)):
        signature = np.array([row[-1] for row in prefixes], dtype=tags.dtype)
        i = identity[signature.tobytes()]
        if holders[i] is not None or any(len(row) != 1+i%3 for row in prefixes):
            raise ValueError("Inconsistent prefixes")
        holders[i] = j//3
    return holders


def distances(log):
    return {i: k for k, members in enumerate(log) for i in members}


def comparison(left, right):
    """Find three marks with the sharpest lower bound on uniform stamp error."""
    a, b = map(distances, (left, right))
    best = None
    count = 0
    for i, j, k in combinations(sorted(a, key=a.get), 3):
        if not (a[i] < a[j] < a[k] and b[i] < b[j] < b[k]):
            continue
        count += 1
        fraction = Fraction(a[j]-a[i], a[k]-a[i])
        error = abs(b[j]-b[i] - fraction*(b[k]-b[i]))/2
        if best is None or best[0] < error:
            best = error, [i, j, k]
    if best is None:
        return dict(triples=0)
    error, origins = best
    return dict(triples=count, origins=origins, left=[a[i] for i in origins],
                right=[b[i] for i in origins], error=str(error))


def prediction(tags, chart, logs):
    """Use only the reserved source tags and the frozen calibration."""
    n = len(chart)
    field = np.zeros((n, len(tags), 2, 3), dtype=np.int64)
    for i, slots in enumerate(chart):
        for k, holder in enumerate(slots):
            signs = tags[:, 3*i+k]
            field[i, :, 0] += signs
            field[holder, :, 1] += signs
    return [np.stack([field[batch].sum(0) for batch in log], axis=1) for log in logs]


def score(chart, logs, tags, reports, receipts, orders):
    expected = prediction(tags, chart, logs)
    if any(not np.array_equal(x, y) for x, y in zip(expected, reports, strict=True)):
        raise ValueError("Missed signed sum")
    n = len(chart)
    holders = identify(tags, receipts)
    if holders != [i for row in chart for i in row] or logs != orders:
        raise ValueError("Missed receipt route or delivery")
    lags = Counter()
    for log in orders:
        arrival = distances(log)
        for k, peer in enumerate(holders):
            lags[arrival[peer]-arrival[k//3]] += 1
    coincident = np.zeros(3, dtype=int)
    for row in reports:
        coincident += (row[:, :, 0] == row[:, :, 1]).sum(axis=(0, 1))
    return dict(sums=sum(x.size for x in expected), held_back=sum(x.size for x in expected[-2:]),
                same_bin_rival_misses=(sum(len(log) for log in logs)*len(tags)-coincident).tolist(),
                lags=sorted(lags.items()), comparison=comparison(*orders[-2:]))


def trial(root, level):
    n = 20*4**level
    first = (50800000, 50900000)[level]
    train = 2*(3*n+16)
    tags, reports, calibration, _, _ = release(root, level, first, train)
    chart, size = blind_panel(tags, reports, 0)
    if blind_panel(tags, reports, 1) != (chart, size):
        raise ValueError("Detectors disagree")
    logs = reader.first_arrivals(chart)
    tags, reports, test, copies, orders = release(root, level, first+train, 32)
    result = score(chart, logs, tags, reports, copies, orders)
    return dict(homes=n, first=first, train=train, reserved=32, calibration=calibration,
                test=test, listeners=size, resolution=reader.resolution(logs, size),
                chart=chart, result=result)


if __name__ == "__main__":
    for level in (0, 1):
        print(json.dumps(trial(Path(sys.argv[1]), level), separators=(",", ":")), flush=True)
