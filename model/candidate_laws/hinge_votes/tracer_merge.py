"""First changes predicted from two early witnesses on Hinge Votes."""

from collections import deque
from functools import lru_cache
import numpy as np
from flint import arb, fmpq as Q
from . import relay, tracer, tracer_inverse as inverse


def source(s, site, signs, words):
    """Three groups at one receiver, with ordinary magnitude calibrated to three."""
    x, y, z = words
    [d] = tracer.clock(x, y, z)
    [k] = [k for k, col in enumerate(z.T) if tracer.spread(col) > 2 * relay.EPS]
    col = z[:, k]
    [slot] = [i for i in range(3) if col[i - 1] == col[i - 2]]
    fits, _ = inverse.predict(x, d, k, col[slot - 1])
    [(word, sign)] = fits
    [corner] = inverse.locate(s, site, d, k, slot, signs, {word})
    return corner, sign


def travel(s, corner):
    """Contact distance from a region of emitting homes. No embedding coordinates."""
    queue = deque(int(h) for h, row in enumerate(s.homes) if corner in row)
    depth = dict.fromkeys(queue, 0)
    while queue:
        h = queue.popleft()
        for i in s.across[h]:
            if i not in depth:
                depth[int(i)] = depth[h] + 1
                queue.append(int(i))
    return depth


def forward(s, signs, corner, sign, sites, single=False):
    depth = travel(s, corner)

    @lru_cache(None)
    def arrival(j):
        n = depth[j]
        change = np.full((3, 3), arb(0), dtype=object)
        for k, i in enumerate(s.across[j]):
            if depth[i] == n - 1:
                slots = (k + int(s.back[j, k]) + 1 - np.arange(3)) % 3
                change[:, k] = int(signs[j][k]) * send(int(i))[slots]
                if single:
                    break
        a = int(sum(signs[j]))
        base = np.array(
            [inverse.quiet(a, int(p))[n - 1] for p in signs[j]], dtype=object
        )
        return base, change

    @lru_cache(None)
    def send(j):
        n = depth[j]
        if n == 0:
            impulse = np.full(3, arb(0), dtype=object)
            [k] = np.flatnonzero(s.homes[j] == corner)
            impulse[k] = arb(Q(sign, 2 if sign == 1 else 3))
            return impulse
        x, v = arrival(j)
        a, p = int(sum(signs[j])), int(signs[j][0])
        z = x[0] - p * inverse.quiet(-a, -p)[n]
        delta = ((2 * x + v) * v).sum() / 15
        return tracer.coefficient(1 + delta) * (
            v.sum(axis=1) + delta * (z / 2 - sum(x) - delta * z)
        )

    results = {}
    for j in sites:
        if depth[j] > 3:
            x, v = arrival(j)
            results[j] = (depth[j], 3 * (x + v))
    return results


def predict(s, signs, early, single=False):
    witnesses = sorted(
        j
        for j, words in early.items()
        if any(tracer.spread(v) > 2 * relay.EPS for v in words[2].T)
    )[:2]
    if len(witnesses) != 2:
        raise ValueError("Missing early witnesses")
    [result] = {source(s, j, signs, early[j]) for j in witnesses}
    return witnesses, result, forward(s, signs, *result, early, single)


def departure(words):
    """Report the first change in the sum and how its other lanes read the clock."""
    _, signs = tracer.calibrate(words[0])
    a = int(sum(signs))
    baseline = np.stack([3 * inverse.quiet(a, int(p)) for p in signs], axis=1)
    for t, packet in enumerate(words, 1):
        possible = np.all(
            abs(packet[None, :, :] - baseline[:, None, :]) <= relay.EPS, axis=1
        )
        if not np.any(possible.all(axis=1)):
            stamp = [int(i + 1) for i in np.flatnonzero(possible.any(axis=1))]
            mean = any(abs(packet.sum(axis=0) - 3 * baseline[t - 1]) > 3 * relay.EPS)
            return t, stamp, mean
    return None, [], False


def score(s, signs, books, other):
    early = {j: x[:3].copy() for j, x in books.items()}
    pair, (corner, sign), forecast = predict(s, signs, early)
    _, _, one = predict(s, signs, early, True)
    result = []
    for j, d, contrast, *_ in other:
        n, values = forecast[j]
        if n != d:
            raise ValueError("Wrong first contact depth")
        report = books[j][n - 1]

        def errors(matrix):
            return sum(
                not (v.is_finite() and arb(x, relay.EPS).contains(v))
                for x, v in zip(report.flat, matrix.flat, strict=True)
            )

        first, options, mean = departure(books[j])
        result.append(
            [j, first, options, bool(mean), errors(values), errors(one[j][1])]
        )
    return dict(pair=pair, corner=corner, change=sign, scored=result)
