"""An invariant pair of readings distinguishes a generator change from a new rate."""

from dataclasses import replace
from functools import cache
from hashlib import sha256
import json
from math import acos, atanh, sqrt, log

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, clock, fringe, law, menu
from .exact import Q, ROOT

WORDS = {3: (0, 1), 11: (8, 9)}
BASE = 14200000
TRIALS = 512
ERROR = sqrt(2 * log(72 / 0.05) / (TRIALS * 6))


def opening(arm):
    return tuple(
        5 if h in clock.ROLES else 8 if arm == 2 and h in clock.SOURCES else 0
        for h in range(20)
    )


def source(arm, r):
    return (3, 0 if r % 2 == 0 else 3, 11)[arm], 1


@cache
def initial(side):
    # Both questions leave the signed reset on 5.
    return tuple(
        replace(row, tag=(5, row.tag[1])) for row in menu.sharp((5, 4)[side]).outlets
    )


def settle(seed, arm, order):
    settings = {h: initial(side) for h, (_, side, _) in clock.ROLES.items()}

    def instrument(h, r, old, heard):
        if h in clock.SOURCES:
            return source(arm, r), None
        if h not in settings:
            return None, None
        if r:
            report = heard[clock.ROLES[h][0]].page
            if report.w < 0:
                settings[h] = clock.change(settings[h], WORDS[report.q])
        return law.JOINT, clock.register(settings[h])

    return law.run(0, seed, opening(arm), instrument, order)


def replay(seed, arm, books):
    def instrument(h, r, book):
        if h in clock.SOURCES:
            return source(arm, r), None
        if h not in clock.ROLES:
            return None, None
        s, side, _ = clock.ROLES[h]
        history = [dict(e.received)[s].page for e in book[1 : r + 1]]
        word = tuple(i for p in history if p.w < 0 for i in WORDS[p.q])
        return law.JOINT, clock.register(clock.change(initial(side), word))

    check(audit.independent(0, seed, opening(arm), books, protocol=instrument) == 5)


def read(book, a, b):
    previous = [1, 1]
    for entry in book[1:]:
        seen = dict(entry.received)
        current = [seen[a].page.w, seen[b].page.w]
        yield [x * y for x, y in zip(previous, current, strict=True)]
        previous = current


def block(arm):
    start = BASE + arm * 1000
    sha = sha256()
    signs = [[[0, 0] for _ in range(6)] for group in clock.GROUPS]
    for seed in range(start, start + TRIALS):
        books = settle(seed, arm, seed % 3)
        replay(seed, arm, books)
        sha.update(bytes.fromhex(digest(books)))
        for k, (s, a, b) in enumerate(clock.GROUPS):
            for target, pair in zip(signs[k], read(books[s], a, b), strict=True):
                target[0] += pair[0]
                target[1] += pair[1]
    return dict(seed=start, books=TRIALS, arm=arm, signs=signs, sha256=sha.hexdigest())


def survey():
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        blocks=[block(k) for k in range(3)],
    )


def predicted(arm, r):
    s = (1 + ROOT / 5) / 2
    c = fringe.cosine(Q(-3) / 5, r // 2 if arm == 1 else r)
    if arm == 2:
        return (1 - s) + s * c, -(1 - s) + s * c
    return s + (1 - s) * c, s - (1 - s) * c


def measured(groups):
    return [
        [sum(v) / (6 * TRIALS) for v in zip(*pair, strict=True)]
        for pair in zip(*groups, strict=True)
    ]


def calibration(first, second):
    g = first[1]
    numerator = second[0] - second[1]

    def infer(contrast, delta):
        length = sqrt((1 + contrast) / 2)
        c = max(-1, min(1, delta / (1 - contrast)))
        return 2 * atanh(length), acos(c)

    if not (-1 < g - ERROR < g + ERROR < 1):
        raise ValueError("Calibration does not resolve a faithful reference")
    gap, theta = infer(g, numerator)
    corners = [
        infer(g + x, numerator + 2 * y)
        for x in (-ERROR, ERROR)
        for y in (-ERROR, ERROR)
    ]
    gaps, angles = zip(*corners, strict=True)
    return dict(
        gap=gap,
        angle=theta,
        principal=theta / gap,
        interval=[min(angles) / max(gaps), max(angles) / min(gaps)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
