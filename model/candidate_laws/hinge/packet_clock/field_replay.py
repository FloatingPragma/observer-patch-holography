"""Exact recurring field and blind phase comparisons from single Hinge releases."""

from fractions import Fraction as Q
from collections import Counter
from hashlib import sha256
from random import Random
import json

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from ..three_regions import rotation
from .field import Patch, elapsed
from .propagation import launches, release, toggle

LINKS = {4: (1022, 1023), 5: (4095, 4092)}
COSINES = (Q(1), Q(-1, 3), Q(7, 9), Q(-1, 9))


def phase(c, n):
    a, b = 1, c
    for _ in range(1, n):
        a, b = b, 2 * c * b - a
    return b, a


def combined(symbol, n):
    """Average of the two branches without square roots."""
    # T_0 = 1, T_1 = (3+2b)/9, b^2 = 6-symbol.
    a, b, c, d = 1, 0, Q(1, 3), Q(2, 9)
    for _ in range(1, n):
        a, b, c, d = (
            c,
            d,
            Q(6 * c + 4 * (6 - symbol) * d, 9) - a,
            Q(6 * d + 4 * c, 9) - b,
        )
    return c, a


def prediction(n):
    return tuple(phase(c, n) for c in COSINES) + tuple(
        combined(t, n) for t in (6, -2, 0)
    )


def unit(c, reading):
    x, y = reading
    return x * x + (y - c * x) ** 2 / (1 - c * c)


def infer(pair, limit):
    found = [n for n in range(1, limit + 1) if phase(COSINES[1], n) == pair]
    if len(found) != 1:
        raise ValueError("Unresolved appointment")
    return found[0]


def run(s, seed, rule, steps, perm, blank=False, edge=None):
    """Pilot first words set the apparatus. Both comparisons use the new run."""
    h, j = LINKS[s.level] if edge is None else edge
    target = targets(s, rule)
    digest = sha256()
    first = release(s, law.opening(s, seed), target, False, 1, digest)
    base = -np.sign(first[0]).astype(np.int8)
    rotated = base.ravel()[perm]
    setup = base * rotated * rotated.ravel()[perm]
    return recorded_edge(s, setup, target, steps, digest, None if blank else (h, j))


def recorded_edge(s, setup, target, steps, digest, edge):
    """Disturb at most one tree side. Check every received word and launch."""
    blank = edge is None
    if not blank:
        h, j = edge
    opening = (
        setup
        if blank
        else toggle(s, setup, h, int(np.flatnonzero(s.across[h] == j)[0]))
    )
    book = release(s, opening, target, False, steps, digest)
    # Independent replay, from the same opening on the same wiring.
    signs, _, counts = law.settle(s, opening, target)
    state = law.start(s, counts.astype(object))
    for row in book:
        state = law.step(s, signs, state)
        assert np.array_equal(state, row)
    observed = launches(s, book)
    assert np.flatnonzero(observed != 3).tolist() == ([] if blank else sorted((h, j)))
    assert np.array_equal(-np.sign(book[0]), setup)
    return book, digest.hexdigest()


def indices(patch, perm, reference):
    here = 3 * patch.ids[patch.active, None] + np.arange(3)
    there = here
    for _ in range(reference):
        there = perm.ravel()[there]
    assert not np.intersect1d(here, there).size
    return here, there


def snapshot(patch, row, pair, gain):
    here, there = pair
    signal = np.zeros((len(patch.ids), 3), dtype=object)
    signal[patch.active] = gain * (row.ravel()[here] - row.ravel()[there])
    return signal


def measure(patch, words, limit):
    # A missing reference is a failed reading, including under the control.
    try:
        tensor = patch.moments(words)
        fields = patch.read(words)
    except ValueError:
        return None, None, None, None
    try:
        interval = elapsed(tensor[0])
    except ValueError:
        interval = None
    try:
        phase_index = infer(fields[1], limit)
    except ValueError:
        phase_index = None
    return interval, phase_index, tensor, fields


def spatial(n):
    w = Q(n * n, 27)
    return 2 * w, -w, 2 * w


def check_cuts(book, patches, perm, reference, stats):
    length = len(book) // 2
    pairs = [indices(p, perm, reference) for p in patches]
    assert not np.intersect1d(np.ravel(pairs[0]), np.ravel(pairs[1])).size
    rng = Random(14130162 + reference)
    comparisons = []
    for p, pair in zip(patches, pairs, strict=True):
        # Shuffle separately. No retrieval by appointment in the opposite book.
        order = list(range(1, length + 1))
        rng.shuffle(order)
        station = []
        for n in order:
            words = snapshot(p, book[2 * n - 1], pair, rng.randint(2, 1000))
            t, k, tensor, fields = measure(p, words, length)
            station.append((t, k, tensor, fields, n))
            stats["cuts"] += 1
            if tensor is None:
                stats["missing"] += 1
                continue
            stats["spatial"] += t == n and tensor == spatial(n)
            stats["phase"] += k == n and fields == prediction(n)
            try:
                stats["linear_match"] += p.moments(words, False) == spatial(n)
            except ValueError:
                stats["linear_missing"] += 1
        comparisons.append(station)

    for direction in (0, 1):
        for t, k, _, _, n in comparisons[direction]:
            other = comparisons[1 - direction]
            phases = (
                []
                if t is None
                else [j for _, _, _, f, j in other if f == prediction(t)]
            )
            moments = (
                [] if k is None else [j for _, _, m, _, j in other if m == spatial(k)]
            )
            stats["other_phases"] += phases == [n]
            stats["other_moments"] += moments == [n]


def mixtures(book, p, perm):
    pair = indices(p, perm, 1)
    cuts = [snapshot(p, row, pair, 1) for row in book[1::2]]
    for x, y in zip(cuts[:-1], cuts[1:], strict=True):
        # Equal amplitudes after removing the known ninefold raw growth.
        z = p.read(9 * x + y)
        for i in (1, 3):
            assert unit(COSINES[i], z[i]) == (1 + COSINES[i]) / 2
    return len(cuts) - 1


def run_experiment(level, seed, rule):
    s = Screen(level)
    _, perm = rotation(s)
    steps = {4: 8, 5: 16}[level]
    book, sha = run(s, seed, rule, steps, perm)
    patches = [Patch(s, h, steps, book[0]) for h in LINKS[level]]
    sums = np.concatenate([(3 * launches(s, book))[None, :], book.sum(axis=2)])
    stats = Counter()
    for p in patches:
        for t in range(4, steps - 3):
            y, control = p.forecast(sums[: t + 3], t)
            truth = sums[t + 4, p.ids[0]]
            stats["forecasts"] += 1
            stats["correct"] += y == truth
            stats["without_ring"] += control == truth
    if rule == "hinge":
        stats["mixed_cuts"] = sum(mixtures(book, p, perm) for p in patches)
    for reference in (1, 2):
        check_cuts(book, patches, perm, reference, stats)
    return dict(
        raw_sha256=sha,
        centres=list(LINKS[level]),
        patch_size=len(patches[0].ids),
        conflicts=[p.conflicts for p in patches],
        counts=dict(stats),
    )


def blank_control():
    s = Screen(4)
    _, perm = rotation(s)
    book, sha = run(s, 14130160, "hinge", 8, perm, blank=True)
    for h in LINKS[4]:
        p = Patch(s, h, 8, book[0])
        for row in book[1::2]:
            words = snapshot(p, row, indices(p, perm, 1), 1)
            assert not words.any()
            assert measure(p, words, 4) == (None,) * 4
    return sha


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return dict(
        blank=blank_control(),
        runs={
            f"{level}-{seed}-{rule}": run_experiment(level, seed, rule)
            for level in LINKS
            for seed, rule in (
                (14130160, "hinge"),
                (14130161, "hinge"),
                (14130161, "flat"),
            )
        },
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
