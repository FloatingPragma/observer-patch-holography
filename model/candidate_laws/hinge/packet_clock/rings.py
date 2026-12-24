"""An equality-only geometry check and two-panel tests on nineteen Hinge sites."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json

import numpy as np

from ..screen import Screen
from .field import unfold
from .front import prepare
from .ranging import read
from .survey import SEED, SOURCES
from .survey_panel import LISTEN, links, measured, rank, right_inverse, samples

SITES = SOURCES + (
    3963,
    3747,
    4027,
    3235,
    3899,
    3491,
    3955,
    3667,
    4019,
    3155,
    3891,
    3411,
)
HOMES = LISTEN[:-1]


def geometry(table):
    """Use only the equality pattern of reported classes. See SURVEY.md for the proof."""
    if len(table) != 19 or any(len(row) != 19 for row in table):
        raise ValueError("Expected three rings and a centre")

    def turn(h):
        return h + 1 if h % 6 else h - 5

    def same(a, b):
        if a is None or a != b:
            raise ValueError("Missing or unequal classes")

    for i in range(19):
        for j in range(19):
            if table[i][j] != table[j][i]:
                raise ValueError("Asymmetric report")
            if i and j and table[i][j] != table[turn(i)][turn(j)]:
                raise ValueError("Broken cyclic equality")
    for start in (1, 7, 13):
        for i in range(start, start + 6):
            same(table[0][start], table[0][i])
            same(table[0][i], table[i][turn(i)])
            same(table[i][turn(turn(i))], table[start][start + 2])
            same(table[i][turn(turn(turn(i)))], table[start][start + 3])
    same(table[0][7], table[0][13])
    for k in (2, 3, 4, 5):
        same(table[1 + k][7], table[1 + (1 - k) % 6][13])
    same(table[7][16], table[1][3])
    same(table[7][5], table[7][10])
    if table[7][14] is None:
        raise ValueError("Missing comparison between the second and third ring")
    # Positive distances assumed for reported off-diagonal classes.
    # In the bisector frame scale coordinates by two. First coordinate in
    # sqrt(3) units, second in unit lengths. The minus root for p is impossible.
    roots = (-1, 3)  # (q - 1)**2 = 4 for the doubled coordinate.

    def rotate(x, y):
        assert (x - y) % 2 == 0
        return (x - y) // 2, (3 * x + y) // 2

    for q in roots:
        if rotate(3, -q) == (3, q):
            continue
        coords = [(0, 0)]
        for point in [(3, -3), (3, q), (3, -q)]:
            for _ in range(6):
                coords.append(point)
                point = rotate(*point)
        classes = {}
        for i, (u, v) in enumerate(coords):
            for j, (x, y) in enumerate(coords):
                label = table[i][j]
                if label is not None:
                    d, rem = divmod(3 * (x - u) ** 2 + (y - v) ** 2, 4)
                    if rem or not d or classes.setdefault(label, d) != d:
                        raise ValueError("Inconsistent distances")
        return classes, coords
    raise ValueError("No compatible distances")


def panel_matrix(d, panel):
    return np.hstack([d[i] for i in panel])


def panels(d):
    stats = {}
    full = []
    for size in range(1, len(d) + 1):
        ranks = Counter()
        for subset in combinations(range(len(d)), size):
            r = rank(panel_matrix(d, subset))
            ranks[str(r)] += 1
            if r == len(SITES):
                full.append(subset)
        stats[str(size)] = dict(ranks)
    pair = next(
        ((a, b) for a, b in combinations(full, 2) if set(a).isdisjoint(b)), None
    )
    return stats, pair if pair else tuple(full[:1])


def weights(inverse, y, d):
    b, den = inverse
    v = y @ b
    if not np.array_equal(v @ d, y * den):
        return None
    return tuple(Q(int(t), den) for t in v)


def aliases(d, singletons):
    solvers = [right_inverse(x[:7]) for x in d]
    hits = Counter()
    for readings in singletons:
        votes = []
        for i, row in enumerate(readings):
            w = weights(solvers[i], row, d[i, :7])
            votes.append(w)
        for i, j in combinations(range(len(votes)), 2):
            if votes[i] is not None and votes[i] == votes[j]:
                hits[f"{HOMES[i]}-{HOMES[j]}"] += 1
    return dict(hits)


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    patch = unfold(s, SITES[0], 40)
    ring = sorted(
        int(h)
        for h, (x, y, side, _, depth) in patch.items()
        if not (x % 2 or y % 2 or side) and depth == 16
    )
    tree = links(s, SITES + tuple(ring))
    control = ring[:4]
    for h in control:
        tree[h] = tree[h][:1]
    opening, _, code, digest = prepare(s, patch, SEED + 3)
    records = []
    table = []
    values = {}

    def receive(ids):
        book, counts = measured(s, opening, ids, tree, digest)
        y = np.stack([samples(book[:, h]) for h in HOMES])
        return book, y, tuple(int(counts[i]) - 3 for i in SITES)

    for h in SITES:
        book, y, _ = receive([h])
        records.append(y)
        row = []
        for j in SITES:
            obs = None if j == h else read(book[1::2, j].sum(axis=1))
            row.append(None if obs is None else obs.ratios)
            if obs is not None:
                values[obs.ratios] = obs.squared
        table.append(row)
    solved, _ = geometry(table)
    assert solved == values
    d = np.stack(records, axis=1)
    stats, chosen = panels(d)
    designs = [panel_matrix(d, panel) for panel in chosen]
    inverses = [right_inverse(x) for x in designs]
    old = aliases(d, records[7:])
    calibration = digest.hexdigest()
    opening, _, other, digest = prepare(s, patch, SEED + 4)
    shifts = [[SITES[(i + j) % 19] for j in (0, 1, 4, 9, 15)] for i in range(19)]
    scores = {}
    for name, cases in (
        ("reserved", [[], *shifts, SITES]),
        ("controls", [[h] for h in control]),
    ):
        counter = Counter()
        for ids in cases:
            _, y, truth = receive(ids)
            assert truth == tuple(int(h in ids) for h in SITES)
            for i, panel in enumerate(chosen):
                w = weights(
                    inverses[i], np.concatenate([y[h] for h in panel]), designs[i]
                )
                counter["fits"] += int(w is not None)
                if w is None:
                    continue
                counter["correct"] += int(w == truth)
                counter["binary"] += int(all(v in (0, 1) for v in w))
                for j, q in enumerate(chosen):
                    if i != j:
                        pred = np.array(w, dtype=object) @ designs[j]
                        counter["transfer"] += int(
                            np.array_equal(pred, np.concatenate([y[h] for h in q]))
                        )
        scores[name] = dict(counter)
    return dict(
        sites=list(SITES),
        frames=[code, other],
        calibration=calibration,
        replay=digest.hexdigest(),
        classes={str(sq): list(map(str, k)) for k, sq in solved.items()},
        ranges=[[solved.get(label) for label in row] for row in table],
        ranks=stats,
        pair=[[HOMES[i] for i in panel] for panel in chosen],
        aliases=old,
        extras=control,
        scores=scores,
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
