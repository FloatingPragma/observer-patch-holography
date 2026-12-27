"""Identify the preparation using only home 0's arrivals in the twelve receipts."""

from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import order

SOURCES = [None, *range(3, 240)]
TARGET = 31
FIRST = 44211000


def launches():
    for i, source in enumerate(SOURCES):
        for case in range(4):
            marks = [k for k in (0, 1) if case & (1 << k)]
            if source is not None:
                marks.append(source)
            yield FIRST+4*i+case, marks


def report(rows, tests):
    """Match the target transcript without any sender or preparation metadata."""
    keys = [tuple(row[k] for k in tests) for row in rows]
    target = keys[SOURCES.index(TARGET)]
    hits = [s for s, key in zip(SOURCES, keys, strict=True) if key == target]
    sizes = Counter(Counter(keys).values())
    return dict(tests=tests, classes=sorted(sizes.items()), tied=len(hits),
                candidates=hits if len(hits) <= 8 else None)


def order_only(hits):
    """Keep ordered sets of simultaneous arrivals. No counts between sets."""
    groups = {}
    for r, k in hits:
        groups.setdefault(r, []).append(k)
    return tuple(tuple(sorted(groups[r])) for r in sorted(groups))


def series(kernel, rule, pool):
    args = list(launches())
    digest = sha256()
    transcripts = []
    for line, data in order.verified(kernel, rule, args, pool):
        digest.update(line)
        slots = [data["near"][j].index(0) for j in data["near"][0]]
        hits = order.read_local(data["books"][0], slots, 0)
        transcripts.append(tuple(map(tuple, hits)))

    rows = [transcripts[i:i+4] for i in range(0, len(args), 4)]
    panels = [[0], [1], [2], [3], [0, 1], [0, 1, 2], [0, 1, 2, 3]]
    ordinal = [list(map(order_only, row)) for row in rows]
    selected = [(s, rows[SOURCES.index(s)]) for s in (TARGET, 59)]
    return dict(rule=rule, first=FIRST, count=len(args), digest=digest.hexdigest(),
                selected=selected, panels=[report(rows, p) for p in panels],
                ordinal=[report(ordinal, p) for p in panels])


if __name__ == "__main__":
    with Pool(6) as pool:
        data = [series(sys.argv[1], rule, pool) for rule in ("scatter", "fixed")]
    print(json.dumps(data, indent=2))
