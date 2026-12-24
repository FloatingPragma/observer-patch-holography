"""Invert the two visible angular modes of a marked Fold sign, with enclosures.

No configured hold, trial label, result sign or scalar bin enters the inversion.
The long recurrence was found numerically. Its verification uses intervals.
"""

from hashlib import sha256
import gzip
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from ..frames import R

ROOT = Path(__file__).parents[1] / "records"
GAIN = 4096
RING = R[0]
LAST = 1_392_637


def words(count):
    """Deduplicate deliveries, but first require agreement at every home."""
    data = gzip.decompress((ROOT / f"homes{count}.json.gz").read_bytes())
    summary = json.loads((ROOT / "results.json").read_text())
    assert sha256(data).hexdigest() == summary["sha256"][str(count)]
    unique = set()
    pages = 0
    for _, _, _, record in json.loads(data):
        for key, _, packet in record:
            assert len(packet) == count
            a, b = packet[0][1]
            assert a == b and len(a) == 2 and all(len(col) == 13 for col in a)
            assert all(pair == [a, a] for _, pair in packet)
            assert tuple(key) in ((6, 0), (6, 3))
            unique.add(tuple(map(tuple, a)))
            pages += 1
    assert pages == 680
    return unique


def angular(y):
    """Canonical orientation. Return the sign and a centre for the phase windows."""
    s = 1 if y[1] > y[4] else -1
    if s < 0:
        y = y[:1] + y[:0:-1]
    assert len(y) == 5
    h = arb(y[1] - y[4]) / (2 * GAIN)
    for k in (1, 2):
        a = 2 * arb.pi() * k / 5
        phase = 2 * a.sin() * h
        x = sum(v * (a * j).cos() for j, v in enumerate(y)) / GAIN
        z = sum(v * (a * j).sin() for j, v in enumerate(y)) / GAIN
        miss = ((x - phase.cos()) ** 2 + (z - phase.sin()) ** 2).sqrt()
        assert miss + arb(5) / (2 * GAIN) < 2 * (arb(1) / 2000).sin()
    return s, h, y


def possible_turns():
    """Signed high-frequency wraps. The only array arithmetic is bounded int64."""
    den = 10**11
    num = 61_803_398_875
    ratio = (arb(5).sqrt() - 1) / 2
    assert abs(ratio * den - num) < 1
    assert (1 + ratio) / (2000 * arb.pi()) + arb(LAST) / den < arb(3) / 10000
    assert LAST * num < 2**63
    for start in range(1, LAST + 1, 100000):
        m = np.arange(start, min(start + 100000, LAST + 1), dtype=np.int64)
        r = (m * num) % den
        for n in m[np.minimum(r, den - r) < 3 * den // 10000]:
            yield int(n)
            yield -int(n)


def columns(t):
    """Independent analytic solution for the two marked probes in gain units."""
    a = 2 * arb.pi() / 5
    u, v = 2 * a.sin() * t, 2 * (2 * a).sin() * t
    b = arb(12).sqrt()
    dc = ((b * t).cos() - 1) * GAIN / 12
    last = (b * t).sin() * GAIN / b
    first = [dc] * 12 + [last]
    first[0] += GAIN
    second = [dc] * 12 + [last]
    for j, i in enumerate(RING):
        second[i] += (1 + 2 * (u - j * a).cos() + 2 * (v - 2 * j * a).cos()) * GAIN / 5
    return first, second


def inside(x, k):
    return abs(x - k) < arb(1) / 2


def bins(col):
    values = tuple(round(float(x)) for x in col)
    assert all(inside(x, k) for x, k in zip(col, values, strict=True))
    return values


def rounded(t):
    return tuple(map(bins, columns(t)))


def exclude_wraps(y):
    """Prove that every admissible reading below the stated cap has zero wrap."""
    _, h, y = angular(y)
    w = 2 * (2 * arb.pi() / 5).sin()
    assert w * (4_600_250 + abs(h)) + arb(1) / 1000 < 2 * arb.pi() * LAST
    for m in possible_turns():
        if abs(m) == LAST:
            continue
        mid = h + 2 * arb.pi() * int(m) / w
        pending = [(mid, arb(1) / (1000 * w), 0)]
        while pending:
            t, d, depth = pending.pop()
            _, b = columns(t + arb(0, d))
            if any(abs(b[i] - k) > arb(1) / 2 for i, k in zip(RING, y, strict=True)):
                continue
            if depth == 50:
                raise ArithmeticError(f"Unresolved bin at wrap {m}")
            pending.extend((t + j * d / 2, d / 2, depth + 1) for j in (1, -1))


def short_prediction(y):
    """Use only the five measured ring bins in the no-wrap interval."""
    sign, h, y = angular(y)
    # Cover all t within 0.001 / w1 of the centre.
    assert 2 * (2 * arb.pi() / 5).sin() > 1
    radius = arb(1) / (4 * GAIN)
    for j in range(-100, 100):
        t = h + (arb(2 * j + 1) + arb(0, 1)) / 200000
        _, b = columns(t)
        if any(abs(b[i] - v) > arb(1) / 2 for i, v in zip(RING, y, strict=True)):
            continue
        assert abs(t - h) < radius
    # Guard against vacuity. A witness at the estimated centre must fit.
    _, second = rounded(h)
    assert tuple(second[i] for i in RING) == y
    return bins(columns(sign * (h + arb(0, radius)))[0])
