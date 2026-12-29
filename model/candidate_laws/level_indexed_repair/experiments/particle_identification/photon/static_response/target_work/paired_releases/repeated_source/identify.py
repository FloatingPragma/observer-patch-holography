"""Finite identification from catchers' joint prices, with preparation controls."""

from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import runpy

F = runpy.run_path(str(Path(__file__).with_name("forecast.py")))
PAIRS = tuple(combinations_with_replacement(range(6), 2))


def prices(exits):
    return tuple(2 - exits.count(j) for j in range(6))


def words(hand, pairs):
    panels = []
    for pair in pairs:
        hand, exits = F["send"](hand, pair)
        panels.append(prices(exits))
    return tuple(panels), hand


def catalogue():
    tables = [defaultdict(set) for _ in range(6)]
    for i, hand in enumerate(F["HANDS"]):
        if hand not in F["STABLE_SET"]:
            continue
        for pair in PAIRS:
            panels, _ = words(hand, [pair] * 5)
            for n in range(1, 6):
                tables[n][panels[:n]].add((i, pair))
    return tables


def ambiguous(catalog):
    for key, cases in sorted(catalog[4].items()):
        first = {}
        for i, pair in sorted(cases):
            first.setdefault(pair, i)
        if len(first) > 1:
            return [(first[pair], pair) for pair in sorted(first)[:2]]
    raise AssertionError("Missing four-round ambiguity")


def variable():
    # Two different fifth pairs can give the same exits even at identical doors.
    for idx, hand in enumerate(F["HANDS"]):
        if hand not in F["STABLE_SET"]:
            continue
        for pair in PAIRS:
            _, after = words(hand, [pair] * 4)
            nominal = words(after, [pair])[0]
            for changed in PAIRS:
                if pair != changed and nominal == words(after, [changed])[0]:
                    return idx, pair, changed
    raise AssertionError("Missing varying-source control")


def audit():
    tables = catalogue()
    unresolved = []
    for table in tables[1:]:
        unresolved.append(sum(len({p for _, p in cases}) > 1 for cases in table.values()))
    assert unresolved == [15, 210, 477, 24, 0]
    assert len({p for cases in tables[5].values() for _, p in cases}) == len(PAIRS)
    assert sum(map(len, tables[5].values())) == 320 * 21
    return tables


if __name__ == "__main__":
    tables = audit()
    print("Six occupied catchers distinguish all 21 fixed pairs in five trials.")
    print("Ambiguous through four:", ambiguous(tables), "Changing-source control:", variable())
