"""Spatially disjoint periodic projections of settled Hinge Turn records."""

from hashlib import sha256
import json

import numpy as np

from ..hinge import law
from ..hinge.packet_clock.field import align, unfold
from ..hinge.screen import Screen
from .kernel import arrivals

CENTRES = (3328, 7424, 11520, 15360, 32000)
SYMBOLS = (-2, 0, -3, 6, -3)


def opening(s, first):
    base = -np.sign(first).astype(np.int8)
    signs = np.ones(s.n_homes, dtype=np.int8)
    active = np.zeros(s.n_homes, dtype=bool)
    visited = set()
    for centre in CENTRES:
        chart = unfold(s, centre, 62)
        if visited.intersection(chart):
            raise ValueError("Detector disks overlap")
        visited.update(chart)
        frame, errors = align(s, chart, base)
        if errors:
            raise ValueError("Not a regular Hinge chart")
        for h, (x, y, side, _, _) in chart.items():
            active[h] = centre != CENTRES[-1]
            signs[h] = frame[h] * (-1 if not side and not x % 12 and not y % 12 else 1)
    op = base * signs[:, None] * signs[s.across]
    parent, _ = law.tree(s)
    cells = np.flatnonzero(parent >= 0)
    h, k = s.slot(cells, parent[cells])
    chosen = active[h] | active[s.across[h, k]]
    i, j = h[chosen], k[chosen]
    op[i, j] *= -1
    op[s.across[i, j], s.back[i, j]] *= -1
    return op, visited, active


def detector(s, centre, first, symbol):
    chart = unfold(s, centre, 16)
    frame, errors = align(s, chart, -np.sign(first).astype(np.int8))
    if errors:
        raise ValueError("Missing sign calibration")
    locations = {}
    for h, (x, y, side, _, _) in chart.items():
        if side or x % 2 or y % 2:
            continue
        i, j = x // 2, y // 2
        w = {
            -3: (2, -1, -1)[(i - j) % 3],
            6: 2,
            -2: 2 * (-1) ** (i % 2),
            0: (2, -1, -1)[i % 3],
        }[symbol]
        locations.setdefault((i % 6, j % 6), (h, frame[h] * (-1) ** ((i + j) % 2) * w))
    if len(locations) != 36:
        raise ValueError("Not a complete period")
    return tuple(locations.values())


def record(seed):
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(6)
    pilot = sha256()
    first = next(arrivals(s, law.opening(s, seed), 1, pilot))
    op, visited, active = opening(s, first)
    centres = list(CENTRES)
    if seed == 14130240:
        centres[:4] = reversed(centres[:4])
    books = [[] for _ in centres]
    digest = sha256()
    for t, row in enumerate(arrivals(s, op, 46, digest)):
        if not t:
            # Score the preparation from neighbours' receipts before processing the disk sums.
            h = np.array(sorted(visited))
            assert np.array_equal(
                abs(row[s.across[h], s.back[h]]),
                np.broadcast_to(6 * (3 + active[h, None]), (len(h), 3)),
            )
            stations = [
                detector(s, c, row, k) for c, k in zip(centres, SYMBOLS, strict=True)
            ]
        for station, book in zip(stations, books, strict=True):
            book.append(int(sum(w * sum(row[h]) for h, w in station)))
    return dict(
        seed=seed,
        centres=centres,
        pilot=pilot.hexdigest(),
        sha256=digest.hexdigest(),
        books=books,
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(record(int(sys.argv[1])), indent=2))
