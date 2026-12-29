"""Reconstruct local periods, matched contacts and remote clock reports."""

from collections import Counter
import gzip
from itertools import groupby
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIMARY = ("blank", "forward", "backward")
LEVELS = {3: 2302, 4: 912, 202: 1338}


def load(name):
    return json.loads(gzip.decompress((HERE / f"{name}.json.gz").read_bytes()))


def bursts(words, slot):
    """Measure an issue group only once a receipt closes it."""
    credit = pilot = 0
    history = []
    for outgoing, block in groupby(words, lambda w: w < 3):
        part = list(block)
        if outgoing:
            assert all(y == (x + 1) % 3 for x, y in zip(part, part[1:]))
            history.append((len(part), credit, pilot))
        else:
            credit += len(part)
            pilot += part.count(3 + slot)
    if words[-1] < 3:
        history.pop()
    return history


def classify(history, start):
    sizes = [n for n, _, _ in history[start:start + 3]]
    if sizes == [2, 2, 2]:
        return "blank"
    if sorted(sizes) != [1, 2, 3]:
        return "other"
    return "forward" if sizes[(sizes.index(3) + 1) % 3] == 1 else "backward"


def repeats(history, k):
    n, credits, pilot = history[k]
    return history[k + 3] == (n, credits + 6, pilot + 2)


def match(row, books):
    ids, doors, slots = row["sites"], row["doors"], row["slots"]
    assert len(set(ids)) == len({tuple(n) for n in row["names"]}) == len(books) == 12
    assert ids[0] == LEVELS[row["level"]]
    for i, words in enumerate(books):
        assert words and max(words) < 6
        if i < 6:
            assert set(doors[i]) == {ids[(i-1) % 6], ids[(i+1) % 6], ids[i+6]}
        assert sorted(doors[i]) == sorted(slots[i])
        order = [w for w in words if w < 3]
        assert all(y == (x + 1) % 3 for x, y in zip(order, order[1:]))
        for side, v in enumerate(doors[i]):
            if v in ids:
                j = ids.index(v)
                peer_op = 3 + slots[j].index(ids[i])
                assert words.count(side) == books[j].count(peer_op)


def circuits(row):
    blank = list(map(bytes.fromhex, row["arms"]["blank"]))
    for label, saved in row["arms"].items():
        books = list(map(bytes.fromhex, saved))
        match(row, books)
        rings = [
            bursts(words, row["slots"][i].index(row["sites"][6+i]))
            for i, words in enumerate(books[:6])
        ]
        starts = sum(classify(v, 0) == label and all(repeats(v, k) for k in range(3))
                     for v in rings)
        signs = [classify(v, 1) for v in rings]
        if label in PRIMARY:
            assert starts == (6 if label == "blank" else 5)
            assert signs == [label] * 6
            assert all(a[:80] == b[:80] for a, b in zip(books[6:], blank[6:]))
            first_failure = min(
                next((k for k in range(1, len(v)-3) if not repeats(v, k)), len(v)-3)
                for v in rings
            )
            yield label, starts, first_failure
        elif label == "both":
            assert all(classify(v, 2) == "backward" for v in rings)
        else:
            assert not any(signs == [x] * 6 for x in PRIMARY)


def confirm(stamps, credit):
    return next(i for i in range(2, len(stamps)+1, 2) if stamps[i-1] >= credit)


def exchanges(pair):
    for (local, remote), initial in zip((pair, pair[::-1]), (2, 6), strict=True):
        for d in (0, 6, 12):
            i = initial + d
            j = confirm(remote, i)
            yield i, j, confirm(local, j)


def compare(row, reports):
    ordinary = [(2, 10, 16), (6, 12, 20)]
    excited = [(2, 8, 16), (6, 10, 20)]
    for arm, pair in reports.items():
        for station, front in zip((9, 6), pair, strict=True):
            raw = bytes.fromhex(row["arms"][arm][station])
            assert len(front) == sum(w >= 3 for w in raw)
            assert all(i <= j for i, j in zip(front, front[1:]))
        actual = list(exchanges(pair))
        if arm in PRIMARY or arm == "both":
            table = ordinary if arm == "blank" else excited
            assert actual == [
                tuple(x+d for x in t) for t in table for d in (0, 6, 12)
            ]
        else:
            assert [actual[0], actual[3]] != excited
    return len(PRIMARY) * 6


def verify(rows, reports):
    assert [(r["level"], r["phase"], r["reverse"]) for r in rows] == [
        (level, phase, rev) for level in LEVELS for phase in range(3)
        for rev in (False, True)
    ]
    limits, count = {}, 0
    for row, pair in zip(rows, reports, strict=True):
        assert set(pair) == set(row["arms"]) == {
            *PRIMARY, "both", "load+", "load-", "hand+", "hand-"
        }
        for label, _, k in circuits(row):
            key = row["level"], row["phase"]
            assert limits.setdefault(key, k) == k
        count += compare(row, pair)
    return limits, count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify(load("books"), load("reports")))
