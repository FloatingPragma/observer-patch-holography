"""Independent replays and hidden offsets on ordinary Hinge openings."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .gap import count, predict
from .propagation import release

BITS = 11
MOD = 1 << BITS
SEEDS = (14130230, 14130231, 14130233, 14130234)


def acquire(s, seed, digest):
    reverse = seed == SEEDS[-1]
    opening = law.opening(s, seed)
    extra = s.n_homes == 20 and seed in SEEDS[2:]
    book = release(
        s, opening, targets(s, "hinge"), reverse, 160 if extra else 72, digest
    )
    rank = np.arange(s.n_corners)[::-1] if reverse else None
    signs, _, counts = law.settle(s, opening, root=7 if reverse else 0, rank=rank)
    state = law.start(s, counts.astype(object))
    for row in book:
        state = law.step(s, signs, state)
        if not np.array_equal(row, state):
            raise AssertionError("Independent replay differs")
    return (book.sum(axis=2).T % MOD).astype(np.int64)


def distances(table):
    """All pairs of different shifts, including comparisons that overlap."""
    windows = np.lib.stride_tricks.sliding_window_view(table[:, :47], 16, axis=1)
    lows = np.full(len(table), 16)
    for k in range(1, 32):
        d = np.count_nonzero(windows[:, :-k] != windows[:, k:], axis=2)
        lows = np.minimum(lows, d.min(axis=1))
    return lows


def compare(rows, rng):
    size = len(rows)
    ix = np.arange(size)
    start = np.array([rng.randint(1, 24) for _ in ix])
    delta = np.array([rng.randint(22, 31) for _ in ix])
    first = rows[ix[:, None], start[:, None] + np.arange(22)]
    later = rows[ix[:, None], (start + delta)[:, None] + np.arange(16)]
    table = predict(first, 71, BITS)
    # Score all remaining sums without making shorter rows wrap around.
    pos = start[:, None] + np.arange(22, 71)
    mask = pos < 72
    exact = ((table[:, 22:] == rows[ix[:, None], np.minimum(71, pos)]) | ~mask).all(
        axis=1
    )
    clean = count(first, later, BITS)
    damage = np.array([rng.sample(range(16), 2) for _ in ix])
    for j in (0, 1):
        col = damage[:, j]
        later[ix, col] = (later[ix, col] + [rng.randint(1, MOD - 1) for _ in ix]) % MOD
        result = count(first, later, BITS)
        if j == 0:
            once = result
    return dict(
        homes=size,
        forecast=int(exact.sum()),
        tail=int(mask.sum()),
        minimum=int(distances(table).min()),
        clean=int((clean == delta).sum()),
        once=int((once == delta).sum()),
        refused=int((once < 0).sum()),
        twice_refused=int((result < 0).sum()),
    )


def trial(level, seed, rng):
    s = Screen(level)
    digest = sha256()
    rows = acquire(s, seed, digest)
    order = list(range(s.n_homes))
    rng.shuffle(order)
    totals = Counter()
    minimum = 16
    for i in range(0, len(order), 1024):
        stats = compare(rows[order[i : i + 1024]], rng)
        minimum = min(minimum, stats.pop("minimum"))
        totals.update(stats)
    if rows.shape[1] > 72:
        totals["alias"] = int(
            ((rows[:, :32] - rows[:, 128:]) % 128 == 0).all(axis=1).sum()
        )
    return dict(
        level=level, seed=seed, sha256=digest.hexdigest(), minimum=minimum, **totals
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    rng = Random(14130235)
    return {
        name: [trial(level, seed, rng) for level in range(stop) for seed in choices]
        for name, stop, choices in (
            ("earlier", 5, SEEDS[:2]),
            ("reserved", 6, SEEDS[2:]),
        )
    }


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
