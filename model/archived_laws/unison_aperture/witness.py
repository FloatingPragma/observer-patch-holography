"""Checks using the earlier estimates and later receipts of the same anonymous charge."""

from itertools import combinations

import numpy as np
from ..unison_counterflow.node import Band, obs, Z, require


def volume(a, b, c):
    return sum(
        a[i] * (b[j] * c[k] - b[k] * c[j])
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    )


def rank(contacts, marks):
    # First four disjoint windows at one port that exclude every affine plane.
    # A missing witness leaves the alternative open.
    for pair, entries in sorted(contacts.items()):
        selected = []
        for start, end, p in sorted(entries):
            if selected and start < selected[-1][1]:
                continue
            selected.append((start, end, p))
            for values in combinations(selected[:-1], 3):
                basis = [row[2] - p for row in values]
                v = volume(*basis)
                if v.admits(0):
                    continue
                home = int(pair[0])
                return dict(
                    pair=list(map(int, pair)),
                    marks=[
                        int(marks[s - 1, home]) for s, _, _ in (*values, selected[-1])
                    ],
                    vectors=[[x.values() for x in r] for r in basis],
                    determinant=v.values(),
                )
    return None


def follow(book, events, starts, marks, dist):
    # Each edge that contains a single packet at a shared ending has only
    # one possible successor. Stop at a tie instead of filling the gap.
    require(len(set(book.values())) == len(book), "ambiguous arrival")
    maximum = 0
    chosen = None
    for start, mu, q in starts:
        key = start
        path = []
        while key in book:
            path.append(key)
            key = book[key]
        if len(path) > maximum:
            maximum = len(path)
            chosen = path, mu, q
    if chosen is None:
        return
    path, mu, q = chosen
    travel = Band(0)
    inferred = Band(0)
    guide = Band(0)
    first, base = path[0]
    extent = 0
    readings = []
    for key in path:
        _, _, legs, before, after = events[key]
        untouched = complex(before[12], before[13])
        seen = complex(after[12], after[13]) * untouched.conjugate()
        # The two transverse readings determine the ratio of the two clocks.
        x, y = obs(after[6]), obs(after[7])
        scale = (mu * mu + x * x + y * y).root()
        span = Band(0)
        for _, sign, length, _, _ in legs:
            require(q == sign, "lost polarity")
            span += length
        phase = obs(-np.angle(seen), 6 * Z)
        travel += 2 * phase / mu
        inferred += span * mu / scale
        guide += span
        row, pair = book[key]
        extent = max(extent, int(dist[base[0], pair[0]]) - 2)
        readings.append([int(pair[0]), int(pair[1]), int(marks[row - 1, pair[0]])])
    return dict(
        count=maximum,
        charge=q,
        weight=mu.values(),
        start=[int(base[0]), int(base[1]), int(marks[first - 1, base[0]])],
        endpoints=readings,
        extent=extent,
        clock=travel.values(),
        inferred=inferred.values(),
        guide=guide.values(),
        match=bool(inferred.l <= travel.h and inferred.h >= travel.l),
    )


def scalar(sequence):
    # Under complete erasure the next input has p=(0,0,pz). Fit the
    # initial energy and pz from the best separated pair of impulses,
    # then compare all remaining impulses. No direct analyzer readings.
    a = Band(1)
    b = Band(0)
    credit = Band(0)
    rows = []
    for R, s, legs, _, _ in sequence:
        a *= R[2, 2]
        b *= R[2, 2]
        for (v, w, _), _, _, _, _ in legs:
            rows.append((-v, a, -w * (1 - v * v) / 2 + v * credit - b))
            b += w
            credit += v * w
        a *= s
        b *= s
    best = 0
    fitted = None
    for (x, y, r), (u, v, t) in combinations(rows, 2):
        det = x * v - y * u
        if det.admits(0):
            continue
        quality = min(abs(det.h), abs(det.l))
        if quality <= best:
            continue
        best = quality
        fitted = (r * v - y * t) / det, (x * t - u * r) / det
    if fitted is None:
        return "scalar_open"
    E, P = fitted
    if E.h <= 0 or E.h < P.l or E.h < -P.h:
        return "scalar_miss"
    if any(not (x * E + y * P - z).admits(0) for x, y, z in rows):
        return "scalar_miss"
    return "scalar_tied"
