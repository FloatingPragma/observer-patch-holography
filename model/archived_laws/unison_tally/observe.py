"""Convert measured echo stamps to comparisons before following any packet."""

from collections import Counter, defaultdict
import numpy as np
from .meters import (
    OPEN,
    OTHER,
    FROM_ZERO,
    CLOSE,
    SIZE,
    PLAIN,
    MARK,
    REBATE,
    ACK_A,
    ACK_B,
    BIRTH,
    SHORT,
    FULL,
    REQUEST,
    RETIRED,
    require,
)


def observe(info, lab, *, impact=True):
    width = SIZE if impact else PLAIN
    n = len(info["neighbors"])

    def once(k):
        x = lab[:, :, k]
        require(np.all((x > 0).sum(axis=0) == 1), "duplicate calibration")
        return x.max(axis=0).astype(np.int64)

    gains = once(OTHER) - once(OPEN)
    require(min(gains) > 0, "watch")
    echoes = lab[:, :, 4 : 4 + n]
    if not np.all((echoes > 0).sum(axis=0) == 1):
        return
    e = echoes.max(axis=0).astype(np.int64) - once(OPEN)[:, None]
    denom = 2 * gains[:, None]
    require(not np.any(e % denom), "rounding")
    distances = e // denom
    require(
        np.array_equal(distances, distances.T) and np.all(distances.diagonal() == 0),
        "reciprocity",
    )
    origin = once(FROM_ZERO) - distances[0] * gains
    # Delete the containing row, slot within the row and all simulator fields.
    meetings = defaultdict(Counter)
    flights = defaultdict(Counter)
    starts = []
    emitted = defaultdict(Counter)
    gates = {}
    views = lab[:, :, 4 + n :].transpose(1, 0, 2).reshape(n, -1, width)
    for h, records in enumerate(views):
        present = records[:, MARK] != 0
        require(not records[~present].any(), "undated")
        for r in records[present]:
            t, res = divmod(int(r[MARK]) - int(origin[h]), int(gains[h]))
            require(res == 0, "uncalibrated")
            counts = list(map(int, r[1:4]))
            for code in ((REBATE, ACK_A, ACK_B) if impact else ()):
                for neighbor, amount in zip(info["neighbors"][h], r[code : code + 3]):
                    if amount:
                        emitted[t - 1, neighbor][code] += int(amount)
            require((t, h) not in meetings, "duplicate event")
            birth = int(r[BIRTH])
            num = sum(counts) + birth
            require(0 <= r[FULL] + r[SHORT] <= sum(counts), "counts")
            if not num:
                continue
            if impact and r[FULL]:
                gates[t, h] = tuple(map(int, r[REQUEST : RETIRED + 1]))
            meetings[t, h] = (num, int(r[SHORT]), int(r[FULL]))
            if birth:
                starts.extend([(t, h)] * birth)
            for x, c in zip(info["neighbors"][h], counts):
                if c:
                    flights[t - 1, x][h] += c
    ending = lab[:, :, CLOSE].max(axis=0).astype(int) - origin
    require(
        not np.any(ending % gains) and len(set(ending // gains)) == 1, "last reading"
    )
    basic = (
        info["neighbors"],
        distances,
        dict(meetings),
        dict(flights),
        sorted(starts),
        int(ending[0] // gains[0]),
    )
    return (*basic, gates, dict(emitted)) if impact else basic


def challenge(rec, lab, *, impact=True):
    n = len(rec["neighbors"])
    a = lab.astype(np.int64)
    # Discard every shared service position and apply per-home affine relabellings.
    for h in range(n):
        pieces = a[:, h, 4 + n :].reshape(-1, SIZE if impact else PLAIN)
        pieces[:] = np.roll(pieces[::-1], h, axis=0)
        a[:, h, : 4 + n] = a[::-1, h, : 4 + n].copy()
        for v in (a[:, h, : 4 + n], pieces[:, MARK]):
            mask = v > 0
            v[mask] = v[mask] * (1 + h % 23) + 43 * h
        a[:, h, 4 + n :] = pieces.reshape(len(a), -1)
    return a
