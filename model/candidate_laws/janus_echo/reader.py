"""Find and use patches that can recover an undisclosed opening sign."""

from collections import deque
from functools import cache
from math import prod
from ..janus import network
from .law import field

PATCHES = (((1, 2, 2), (3, 4, 5)), ((1, 1, 8), (2, 3, 6), (4, 5, 8)))


def distances(near, source):
    out = {source: 0}
    queue = deque([source])
    while queue:
        h = queue.popleft()
        for j in near[h]:
            if j not in out:
                out[j] = out[h] + 1
                queue.append(j)
    if len(out) != len(near):
        raise ValueError("Disconnected contacts")
    return tuple(out[i] for i in range(len(near)))


@cache
def forecast(level):
    near = network.levels()[level][0].across.tolist()
    dist = distances(near, 0)
    rows = [tuple(1 << h for h in range(len(near)))]
    for _ in range(max(dist)):
        prev = rows[-2] if len(rows) > 1 else rows[0]
        now = rows[-1]
        rows.append(
            tuple(
                prev[h] ^ now[h] ^ now[a] ^ now[b] ^ now[c]
                for h, (a, b, c) in enumerate(near)
            )
        )
    return dist, tuple(rows)


def span(pairs):
    """Echelon basis with the contributing (entry, home) addresses."""
    pivots = {}
    for address, value in pairs:
        subset = {address}
        while value:
            i = value.bit_length() - 1
            if i not in pivots:
                pivots[i] = (value, subset)
                break
            v, s = pivots[i]
            value ^= v
            subset ^= s
        if 0 in pivots:
            return tuple(sorted(pivots[0][1])), None
    # An opening flip with source 0 reversed but no observed product changed.
    change = 1
    for i, (v, _) in sorted(pivots.items()):
        if (change & v).bit_count() % 2:
            change |= 1 << i
    return None, change


def queries(level, low, high, last):
    d, rows = forecast(level)
    return [
        ((r, h), rows[r][h])
        for r in range(last, low - 1, -1)
        for h, k in enumerate(d)
        if low <= k <= high
    ]


@cache
def detectors(level):
    return tuple(span(queries(level, *limits))[0] for limits in PATCHES[level])


def blind(books, selection):
    """Only own reports. This projection strips receipts and all copied origins."""
    return {(r, h): books[h][r].reply for r, h in selection}


def recover(readings):
    return prod(field(word) for word in readings.values())
