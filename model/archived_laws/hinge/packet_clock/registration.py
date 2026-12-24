"""Match bearing records in independent local frames without surveyed positions."""

from collections import Counter, defaultdict
from itertools import combinations, permutations
import json
from random import Random
from typing import NamedTuple

import numpy as np

from ..screen import Screen
from .azimuth import ORDERS, bearing, filtered, shapes
from .bearings import trial
from .field import unfold
from .rings import SITES
from .survey_panel import links

SEED = 14130222
LOCAL = (0, 2, 4)


def steps(d):
    x, y = d
    return max(abs(x), abs(y), abs(x + y))


def squared(d):
    x, y = d
    return x * x + x * y + y * y


def rotate(d, n, mirror):
    x, y = d
    if mirror:
        x, y = y, x
    for _ in range(n):
        x, y = -y, x + y
    return x, y


class Change(NamedTuple):
    turn: int
    reflection: bool
    shift: tuple

    def apply(self, d):
        a, b = rotate(d, self.turn, self.reflection)
        return a + self.shift[0], b + self.shift[1]


def align(left, right):
    """Two corresponding displacements fix the frame if their difference has trivial stabilizer."""
    common = [
        (x, y)
        for x, y in zip(left, right, strict=True)
        if x is not None and y is not None
    ]
    for (x, y), (u, v) in combinations(common, 2):
        matches = []
        for n in range(6):
            for mirror in (False, True):
                a, b = rotate(x, n, mirror)
                f = Change(n, mirror, (y[0] - a, y[1] - b))
                if f.apply(u) == v:
                    matches.append(f)
        if not matches:
            raise ValueError("Incompatible calibration pair")
        if len(matches) == 1:
            f = matches[0]
            if any(f.apply(d) != z for d, z in common):
                raise ValueError("Calibration did not transfer")
            return f, len(common) - 2
    return None, 0


def register(records):
    changes = {}
    checks = 0
    for i, j in permutations(range(len(records)), 2):
        transform, count = align(records[i], records[j])
        if transform is not None:
            changes[i, j] = transform
            checks += count
    loops = 0
    for i, j, k in combinations(range(len(records)), 3):
        if all(edge in changes for edge in ((i, j), (j, k), (k, i))):
            for d in ((0, 0), (1, 0), (0, 1)):
                assert (
                    changes[k, i].apply(changes[j, k].apply(changes[i, j].apply(d)))
                    == d
                )
            loops += 1
    return changes, dict(pairs=len(changes), additional=checks, triangles=loops)


def read(words):
    answers = [
        d for phase in (0, 1) if (d := bearing(words[phase::2], LOCAL)) is not None
    ]
    if len(answers) == 1:
        return answers[0], False
    return None, bool(answers)


def index(reports):
    """Preserve both collisions and the absence of a match."""
    positions = defaultdict(list)
    radii = defaultdict(list)
    for k, d in enumerate(reports):
        if d is not None:
            positions[d].append(k)
            radii[squared(d)].append(k)
    return positions, radii


def identify(queries, change, catalogue):
    """Predict a destination reply. No access to its order in the other book."""
    for k, d in enumerate(queries):
        if d is None:
            continue
        target = change.apply(d)
        if 3 <= steps(target) <= 6:
            yield k, target, catalogue.get(target, [])


def unseen(sites, world):
    out = []
    for h, (x, y, side, _, r) in world.items():
        if side or h in sites:
            continue
        if not (x % 2 or y % 2) and 16 <= r <= 24:
            out.append(int(h))
    return sorted(out)


def next_triple(d, words):
    """Score only. Use local sample ordinals kept outside the bearing reader."""
    y = filtered(words[1::2])
    t = next((k for k, row in enumerate(y) if any(row)), None)
    k = 2 * steps(d) - 5
    if t != k or k < 0 or t + 3 >= len(y):
        return False, False
    predicted = shapes(d)[:, list(LOCAL)]
    return True, np.array_equal(
        predicted[k + 3] * sum(y[k]), y[k + 3] * sum(predicted[k])
    )


def acquire(s, world, tree, orders, sites, seed, rng):
    receive, digest, code = trial(s, world, tree, SITES, orders, seed)
    data = [[] for _ in SITES]
    swapped = [[] for _ in SITES]
    expected = [set() for _ in SITES]
    counts = Counter()
    for trial_id, h in enumerate(sites):
        for j, words in enumerate(receive([h])):
            prefix = (
                words[rng.randrange(2) : 28] * rng.choice((-1, 1)) * rng.randint(2, 200)
            )
            d, tie = read(prefix)
            data[j].append(d)
            swapped[j].append(read(prefix[:, [1, 0, 2]])[0])
            counts["ties"] += int(tie)
            counts["read"] += int(d is not None)
            if d is not None:
                on_time, correct = next_triple(d, words)
                counts["first"] += int(on_time)
                counts["following"] += int(correct)
            # Controller classification for scoring only, after the reader.
            x, y = world[h][:2]
            u, v = world[SITES[j]][:2]
            if not ((x - u) % 2 or (y - v) % 2):
                distance = steps(((x - u) // 2, (y - v) // 2))
                if 3 <= distance <= 6:
                    expected[j].add(trial_id)
                    counts["eligible"] += 1
                    counts["correct_step"] += int(
                        d is not None and steps(d) == distance
                    )
    return (
        data,
        swapped,
        expected,
        dict(frame=code, sha256=digest.hexdigest(), scores=dict(counts)),
    )


def match(data, swapped, expected, changes, rng):
    orders = []
    primary = []
    altered = []
    for good, bad in zip(data, swapped, strict=True):
        order = list(range(len(good)))
        rng.shuffle(order)
        orders.append(order)
        primary.append([good[i] for i in order])
        altered.append([bad[i] for i in order])
    lookups = [index(book) for book in primary]
    others = [index(book)[0] for book in altered]
    counts = Counter()
    for (i, j), change in changes.items():
        counts["eligible"] += len(expected[i] & expected[j])
        lookup, radial = lookups[j]
        for k, target, choices in identify(primary[i], change, lookup):
            counts["predictions"] += 1
            counts["unmatched"] += int(not choices)
            counts["ties"] += int(len(choices) > 1)
            truth = orders[i][k]
            if len(choices) == 1:
                found = orders[j][choices[0]] == truth
                counts["right"] += int(found)
                counts["wrong"] += int(not found)
            coarse = radial.get(squared(target), [])
            counts["range_unique"] += int(len(coarse) == 1)
            false = others[j].get(target, [])
            counts["swapped_right"] += int(
                len(false) == 1 and orders[j][false[0]] == truth
            )
            counts["swapped_wrong"] += int(
                len(false) == 1 and orders[j][false[0]] != truth
            )
    return dict(counts)


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    patch = unfold(s, SITES[0], 42)
    test = unseen(SITES, patch)
    off = sorted(
        int(h)
        for h, (x, y, side, _, r) in patch.items()
        if not side and r == 16 and (x % 2 or y % 2)
    )
    assert len(test) == 90 and len(off) == 24
    tree = links(s, (*SITES, *test, *off))
    rng = Random(SEED + 2)
    orders = [rng.choice(ORDERS) for _ in SITES]
    records, _, _, calibration = acquire(s, patch, tree, orders, SITES, SEED, rng)
    changes, frames = register(records)
    data, swapped, expected, validation = acquire(
        s, patch, tree, orders, test, SEED + 1, rng
    )
    result = match(data, swapped, expected, changes, rng)
    _, _, _, negative = acquire(s, patch, tree, orders, off, SEED + 3, rng)
    return dict(
        training=calibration,
        frames=frames,
        unseen=validation,
        matches=result,
        other=negative,
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
