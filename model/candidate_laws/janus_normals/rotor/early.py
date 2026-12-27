"""Identify the input to a second reply without receipt addresses or activity times."""
from math import comb, log, sqrt
from pathlib import Path
import json

import numpy as np


def decode(positive, flips):
    """Only two local bits per home and opening. Keep false candidates visible."""
    if positive.shape != flips.shape or positive.ndim != 2:
        raise ValueError("Expected matched tag and flag panels")
    if positive.dtype != bool or flips.dtype != bool:
        raise ValueError("Only binary records")
    if np.any(flips & ~positive):
        raise ValueError("Reversal on a negative local tag")
    rows = []
    for h, column in enumerate(flips.T):
        hits = int(column.sum())
        choices = []
        if hits:
            choices = np.flatnonzero(positive[column].all(0)).tolist()
            choices.remove(h)
        rows.append([hits, choices])
    return rows


def links(rows):
    if any(n and (n < 20 or len(options) != 1) for n, options in rows):
        raise ValueError("Unresolved early link")
    return [(v[0], j) for j, (n, v) in enumerate(rows) if n]


def circuits(edges):
    """List each directed cycle once in traversal order."""
    peer = dict(edges)
    if len(peer) != len(edges):
        raise ValueError("Inconsistent source")
    result = []
    for start in sorted(peer):
        walk = [start]
        while walk[-1] in peer and peer[walk[-1]] not in walk:
            walk.append(peer[walk[-1]])
        if peer.get(walk[-1]) == start and min(walk) == start:
            result.append(walk)
    return result


def error_budget():
    """Union bound for false survivors or fewer than twenty flags on a true edge."""
    low = sum(comb(2304, k)*47**(2304-k) for k in range(20))/48**2304
    return (20*19+80*79)*2**-20+100*low


def limits(histogram):
    # Signed dot products in order -1, -1/sqrt(5), 1/sqrt(5), 1.
    n = sum(histogram)
    if n < 1:
        raise ValueError("Empty estimate")
    lo, a, b, hi = histogram
    mean = (hi-lo+(b-a)/sqrt(5))/n
    half = sqrt(2*log(10000)/n)
    return mean, mean-half, mean+half


def assess(row, *, arrival=False):
    early = links(row["flags"])
    forecasts = row["forecast"]
    if len(forecasts) != len(early):
        raise ValueError("Incomplete panel")
    active = [n for n, _ in row["flags"] if n]
    positive, excluded = [], 0
    for (i, j), (a, b, on, off) in zip(early, forecasts, strict=True):
        if (i, j) != (a, b):
            raise ValueError("Link changed")
        target = 1/3 if arrival else (3+sqrt(5))/18
        for counts, predicted in ((on, target), (off, 0)):
            mean, low, high = limits(counts)
            if not low <= predicted <= high:
                excluded += 1
            if predicted:
                positive.append((mean, low, high))
    return dict(links=len(early), rings=circuits(early), flags=[min(active), max(active)],
                excluded=excluded, positive=sum(low > 0 for _, low, _ in positive),
                smallest_lower=min(low for _, low, _ in positive))


def records():
    path = Path(__file__).with_name("early.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    print("Identification bound", error_budget())
    for record in records():
        print(record["homes"], assess(record))
