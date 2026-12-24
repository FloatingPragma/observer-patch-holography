"""Which sign reports can two separated readers make on the actual first words?"""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .blocks import detectors, layout
from .pairs import change_frame
from .replay import flip, release, update


def measure(level, rule):
    screen = Screen(level)
    target = targets(screen, rule)
    corner, ring = next(iter(layout(screen, None, True).items()))
    a, b = ring[0], ring[3]
    left, right = [h for h, _, _ in detectors(screen, ring)]
    homes = screen.across[[left, right]].ravel()
    assert len(set(homes)) == 6
    base, _, _ = law.settle_one_by_one(screen, law.opening(screen, 611003), target)
    digest = sha256()
    pairs = Counter()
    for switch in product((False, True), repeat=6):
        opening = change_frame(screen, base, homes[list(switch)])
        if target[corner] * opening[a] * opening[b] == 1:
            opening = change_frame(screen, opening, [a[0]])
        both = flip(screen, flip(screen, opening, *a), *b)
        local = []
        for start in (opening, both):
            rows = release(screen, start, target, 0, 1)
            update(digest, rows)
            local.append(rows[1][[left, right]])
        x, y = np.concatenate(local, axis=1)
        pairs[tuple(x), tuple(y)] += 1
    assert len(pairs) == 32 and set(pairs.values()) == {2}
    return pairs, digest.hexdigest()


def agreement(pairs):
    """Enumerate all 256 x 256 deterministic binary decisions, no communication."""
    x, y = [sorted(set(values)) for values in zip(*pairs, strict=True)]
    assert len(x) == len(y) == 8

    # The sign of the product on the two changing lanes is shared up to reversal.
    def label(words):
        a, b = (
            first
            for first, last in zip(words[:3], words[3:], strict=True)
            if first != last
        )
        return int(np.sign(a * b))

    adjacency = np.array([[(l, r) in pairs for r in y] for l in x], dtype=np.int64)
    assert np.all(adjacency.sum(axis=0) == 4) and np.all(adjacency.sum(axis=1) == 4)
    assert np.array_equal(adjacency, [[label(l) != label(r) for r in y] for l in x])
    decisions = np.array(list(product((0, 1), repeat=8)), dtype=np.int64)
    yes = decisions @ adjacency @ decisions.T
    no = (1 - decisions) @ adjacency @ (1 - decisions).T
    kept = yes + no
    always = kept == 32
    assert int(always.sum()) == 4
    assert set(yes[always]) == {0, 16, 32}
    exact = (yes == 9 * no) & (no > 0)
    assert int(kept[exact].max()) == 20

    # A spurious 9:1 after coincidence selection. Each detector votes yes
    # unless the first changed lane and the unused lane are both negative.
    def vote(words):
        same = [first == last for first, last in zip(words[:3], words[3:], strict=True)]
        return words[same.index(False)] > 0 or words[same.index(True)] > 0

    histogram = Counter((vote(l), vote(r)) for l, r in pairs)
    assert histogram == {
        (True, True): 18,
        (False, False): 2,
        (False, True): 6,
        (True, False): 6,
    }
    return int(exact.sum())


def collect():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    report = {}
    for level in (1, 2, 3):
        for rule in ("hinge", "flat"):
            pairs, digest = measure(level, rule)
            report[f"{level}-{rule}"] = dict(
                sha256=digest, exact_with_disagreement=agreement(pairs)
            )
    return report


if __name__ == "__main__":
    report = collect()
    assert report == json.loads(Path(__file__).with_name("reports.json").read_text())
    print(report)
