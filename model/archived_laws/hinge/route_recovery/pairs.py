"""Interference from two actual tree repairs around a six-home ring."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .replay import flip, release, update
from .routes import observed


def ring(screen, corner, offset):
    at, slots = np.nonzero(screen.homes == corner)
    outgoing = dict(zip(at, slots, strict=True))
    h = min(outgoing)
    visits = []
    for _ in range(6):
        k = outgoing[h]
        visits.append((int(h), int(k)))
        h = screen.across[h, k]
    assert len(outgoing) == len(set(visits)) == 6 and h == visits[0][0]
    return visits[offset:] + visits[:offset]


def change_frame(screen, signs, homes):
    phase = np.ones(screen.n_homes, dtype=np.int8)
    phase[homes] = -1
    return phase[:, None] * signs * phase[screen.across]


def compare(screen, visits, control, reports):
    """The central home predicts the neighbours' returns from its own first batch."""
    returns = []
    for i in (2, 5):
        h, _ = visits[i]
        sources = [visits[j][0] for j in ((1, 3) if i == 2 else (0, 4))]
        lanes = [int(np.flatnonzero(screen.across[h] == g)[0]) for g in sources]
        (unused,) = set(range(3)) - set(lanes)
        incoming = np.sign(control[1][h]).astype(int)
        r = int(incoming[lanes].prod())
        for n, trial in enumerate(reports, 1):
            delta = trial[1][h] - control[1][h]
            expected = np.zeros(3, dtype=int)
            for bit, k in enumerate(lanes):
                if n & (1 << bit):
                    expected[k] = 3 * incoming[k]
            assert np.array_equal(delta, expected)
            back = []
            for k in (*lanes, unused):
                g, j = screen.across[h, k], screen.back[h, k]
                back.append(int(trial[2][g, j] - control[2][g, j]))
            a, b, dark = back
            assert a == 3 * (1, -2 * r, 1 - 2 * r)[n - 1]
            assert b == 3 * (-2 * r, 1, 1 - 2 * r)[n - 1]
            assert dark == -2 * incoming[unused] * int(delta.sum())
            assert a * a + b * b + dark * dark == 9 * int(delta @ delta)
        returns.append(1 - 2 * r)
    return tuple(returns)


def extra_input(screen, start, target, visits, rank, digest):
    """A second repair at the same sender changes only one input at the detector."""
    sender, side = visits[1]
    receiver = visits[2][0]
    opposite = (side + 2) % 3
    root = int(screen.homes[sender, opposite])
    other = flip(screen, start, sender, opposite)
    other = flip(screen, other, sender, (side + 1) % 3)
    blank = release(screen, start, target, root, 2, rank)
    trial = release(screen, other, target, root, 2, rank)
    for rows in (blank, trial):
        update(digest, rows)
    delta = trial[1][receiver] - blank[1][receiver]
    assert sorted(map(abs, delta)) == [0, 0, 6]
    actual = []
    for g, j in zip(screen.across[receiver], screen.back[receiver], strict=True):
        actual.append(abs(int(trial[2][g, j] - blank[2][g, j])))
    assert sorted(actual) == [6, 12, 12]


def run_corner(screen, start, target, corner, offset, rank, digest):
    visits = ring(screen, corner, offset)
    a, b = visits[0], visits[3]
    extra_input(screen, start, target, visits, rank, digest)
    cells = [visits[i][0] for i in (3, 4)]
    for relative in (1, -1):
        prep = (
            start
            if start[a] * start[b] == relative
            else change_frame(screen, start, [a[0]])
        )
        seen = []
        for opening in (prep, change_frame(screen, prep, cells)):
            left = flip(screen, opening, *a)
            right = flip(screen, opening, *b)
            both = flip(screen, left, *b)
            reports = [
                release(screen, x, target, corner, 2, rank)
                for x in (opening, left, right, both)
            ]
            for j, rows in enumerate(reports):
                update(digest, rows)
                assert (rows[0][:, 0] - 3).sum() == 2 * j.bit_count()
            blank = reports[0]
            signs = observed(blank[1])
            assert signs[a] * signs[b] == relative
            x, y = compare(screen, visits, blank, reports[1:])
            assert (x != y) == (relative * target[corner] == -1)
            seen.append((x, y))
        assert tuple(2 - v for v in seen[0]) == seen[1]
        yield from seen


def measure(level, rule, repeat=False):
    screen = Screen(level)
    seed = 723581 if repeat else 321
    rank = np.arange(screen.n_corners)[::-1] if repeat else None
    target = targets(screen, rule)
    start, _, _ = law.settle_one_by_one(
        screen, law.opening(screen, seed), target, rank=rank
    )
    corners = np.flatnonzero(screen.ring_size == 6)
    if repeat:
        corners = corners[:1]
    counts = Counter()
    digest = sha256()
    for c in corners:
        for i in range(6 if repeat else 1):
            for x, y in run_corner(screen, start, target, int(c), i, rank, digest):
                counts[f"{x},{y}"] += 1
    return dict(pairs=dict(sorted(counts.items())), sha256=digest.hexdigest())


def collect():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    return {
        f"{level}-{rule}": [measure(level, rule), measure(level, rule, True)]
        for level in (1, 2, 3)
        for rule in ("hinge", "flat")
    }


if __name__ == "__main__":
    report = collect()
    assert report == json.loads(Path(__file__).with_name("pairs.json").read_text())
    for name, (main, control) in report.items():
        print(name, main["pairs"], control["pairs"])
