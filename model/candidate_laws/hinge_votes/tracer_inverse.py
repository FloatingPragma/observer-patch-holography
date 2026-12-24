"""Identify a relative launch change from one arrival without a known gain."""

from functools import lru_cache
from collections import deque
from flint import arb, fmpq as Q
import numpy as np
from ..hinge_ratio.phase import templates
from . import relay, tracer


@lru_cache(None)
def quiet(a, side):
    signs = np.array([a, a, -a], dtype=object) * Q(1)
    return templates(2 * signs, 2 - signs * a * Q(4, 5), 16)[:, int(side != a) * 2] / 2


def forecast(a, word, sign):
    """First two equal changes, and the difference of the exceptional third entry."""
    common = arb(0)
    extra = arb(Q(sign, 2 if sign == 1 else 3)) * word[0]
    for n, (p, r) in enumerate(zip(word, word[1:]), 1):
        turn = a * (-1) ** (len(word) - n)
        if abs(turn - p + r) != 1:
            return None
        x = quiet(turn, p)[n - 1]
        z = x - p * quiet(-turn, -p)[n]
        total = 2 * quiet(turn, turn)[n - 1] + quiet(turn, -turn)[n - 1]
        internal = Q(5, 2) * z - total
        change = common + extra
        ratio = (
            1
            + (2 * x * (2 * common + change) + 2 * common * common + change * change)
            / 15
        )
        k = tracer.coefficient(ratio)
        common = r * (k * (Q(5, 2) * z + common + (ratio - 1) * internal) - z)
        extra = r * k * extra
    if not common.is_finite() or not extra.is_finite():
        raise ValueError("Invalid prediction")
    return common, extra


def sequences(a, last, d):
    """Grow admissible words backwards from the receiver."""
    if d == 1:
        yield (last,)
    else:
        for p in (-1, 1):
            if abs(-a - p + last) == 1:
                for prefix in sequences(-a, p, d - 1):
                    yield prefix + (last,)


def predict(first, d, lane, common):
    """The receiver supplies just one of the repeated words on the alarm lane."""
    gain, signs = tracer.calibrate(first)
    a = int(sum(signs))
    last = int(signs[lane])
    background = quiet(a, last)[d - 1]
    fits = {}
    widths = {}
    for word in sequences(a, last, d):
        for sign in (-1, 1):
            values = forecast(a, word, sign)
            offset, extra = values
            widths[word, sign] = gain * abs(extra)
            baseline = gain * (background + offset)
            if baseline.overlaps(arb(common, relay.EPS)):
                fits[word, sign] = baseline + gain * extra
    return fits, widths


def distances(width, unit, bits):
    """Integer distances of either sign. No clock or upper limit is supplied."""
    if unit <= 0 or width < 0:
        raise ValueError("Invalid scale or width")
    error = Q(1, 1 << bits)
    lo = (width - error) / unit
    hi = (width + error) / unit
    scale = Q(1)
    results = []
    d = 1
    while scale / 2 >= lo:
        if lo <= 0 and scale / 2 <= hi:
            return results, d
        for sign, x, y in ((1, 43, 50), (-1, 32, 37)):
            if scale * x <= 100 * hi and scale * y >= 100 * lo:
                results.append(sign * d)
        scale *= Q(2, 5)
        d += 1
    return results, None


def locate(s, j, d, lane, slot, signs=None, words=None):
    """Find every corner with one shortest path ending on this side and slot."""
    paths = {j: (j,)}
    depth = {j: 0}
    queue = deque([j])
    nearest = {}
    while queue:
        h = queue.popleft()
        for i, v in enumerate(s.homes[h]):
            if v not in nearest:
                nearest[v] = (depth[h], paths[h], i)
            elif nearest[v][0] == depth[h]:
                nearest[v] = (depth[h], None, None)
        if depth[h] >= d:
            continue
        for other in s.across[h]:
            k = int(other)
            if k not in paths:
                paths[k] = (k,) + paths[h] if paths[h] else None
                depth[k] = depth[h] + 1
                queue.append(k)
            elif depth[k] == depth[h] + 1:
                paths[k] = None
    candidates = []
    for v, (dist, path, corner) in nearest.items():
        if dist != d or not path or path[-2] != s.across[j, lane]:
            continue
        word = []
        for u, w in zip(path, path[1:]):
            [k] = np.flatnonzero(s.across[w] == u)
            if signs is not None:
                word.append(int(signs[w, k]))
            corner = (int(k + s.back[w, k]) + 1 - corner) % 3
        if corner == slot and (words is None or tuple(word) in words):
            candidates.append(int(v))
    return sorted(candidates)


def challenge(s, j, signs, first, second, alarm, coarse, sign, source):
    [lane] = [k for k in range(3) if tracer.spread(alarm[:, k]) > 2 * relay.EPS]
    values = alarm[:, lane]
    [slot] = [i for i in range(3) if values[i - 1] == values[i - 2]]
    # Keep the width and exceptional value outside the repeated-word reader.
    [d] = tracer.clock(first, second, alarm)
    fits, widths = predict(first, d, lane, values[slot - 1])
    candidates = locate(s, j, d, lane, slot, signs, {word for word, label in fits})
    hidden = arb(values[slot], relay.EPS)
    width = arb(tracer.spread(values), 2 * relay.EPS)
    spans = {label for (_, label), val in widths.items() if val.overlaps(width)}
    matches = {
        (word, label) for (word, label), val in fits.items() if hidden.contains(val)
    }
    labels = {label for word, label in fits}
    unit = abs(first[0, 0])
    options, tail = distances(tracer.spread(values), unit, relay.BITS)
    low, begin = distances(max(map(tracer.spread, coarse.T)), unit, 16)
    if len(options) != 1 or tail:
        raise ValueError(("Unresolved range", j, options, tail))
    unsigned = locate(s, j, abs(options[0]), lane, slot)
    if options != [sign * d] or (sign * d not in low and (begin is None or begin > d)):
        raise ValueError("Distance missed")
    if (
        sign not in spans
        or sign not in labels
        or sign not in {v for w, v in matches}
        or source not in candidates
        or source not in unsigned
    ):
        raise ValueError(("Missed held record", j, d, labels, spans, candidates))
    return dict(
        words=len(fits),
        hits=len(matches),
        signs=len(labels),
        spans=len(spans),
        corners=candidates,
        range=options[0],
        coarse=low,
        tail=begin,
        unsigned=unsigned,
    )
