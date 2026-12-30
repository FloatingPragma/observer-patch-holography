"""Read the first return without a source key. Audit all arms independently."""

from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
PRE = LAB["LAB"]
SITES = {85: 1, 100: 2, 106: 4}


def decoder(word):
    """Stop at the first return from 9. Take only the book at observer 2."""
    assert word[:12] == bytes([3])*11 + bytes([64])
    for i, op in enumerate(word[12:]):
        if op == 3:
            continue
        assert op % 8 == 4 and 8 <= op//8 < 16
        return i, op//8 - 8
    raise ValueError("No complete return")


def first(path):
    return tuple(path[:path.index(2, 1)+1])


def dictionary(paths):
    codes = defaultdict(set)
    for _, path in paths.values():
        trip = first(path)
        assert len(trip) % 2 == 1
        flags = sum(bit for h, bit in SITES.items() if h in trip)
        codes[(len(trip)-1)//2, flags].add(trip)
    assert all(len(trips) == 1 for trips in codes.values())
    return {k: next(iter(v)) for k, v in codes.items()}


def backward(prep, trip):
    """Which marks, already present before prep, can reach this return?"""
    reaches = set(trip)
    for u, v in zip(prep[-2::-1], prep[:0:-1], strict=True):
        if v in reaches:
            reaches.add(u)
    return reaches


def unions(paths):
    """Compare with forward transport of a separate singleton at every home."""
    fixed = {}
    for h, (prep, path) in paths.items():
        trip = first(path)
        tags = {v: {v} for v in set(prep) | set(trip)}
        for route in (prep, trip):
            for u, v in zip(route, route[1:]):
                tags[v].update(tags[u])
        fixed[h] = backward(prep, trip)
        assert tags[2] == fixed[h]
    _, pairs = PRE["classify"](paths)
    assert {(h, k) for h, k, _ in pairs if fixed[h] == fixed[k]} == {
        (73, 75), (77, 104), (106, 112), (106, 114), (112, 114)}
    return fixed


def lower_bound(codes):
    """Every two of the four long paths cover the whole union of the four."""
    long = [set(trip) for (ticks, _), trip in codes.items() if ticks == 41]
    assert len(long) == 4
    union = set.union(*long)
    assert all(x | y == union for x, y in combinations(long, 2))
    assert {frozenset(union - v) for v in long} == {
        frozenset({85, 114}), frozenset({100}), frozenset({106}), frozenset({112})}
    for b in SITES.values():
        assert len({(n, flags & ~b) for n, flags in codes}) < len(codes)


def strip(pages):
    return {h: bytes(op % 8 for op in bytes.fromhex(word)).hex() for h, word in pages.items()}


def verify_payload(route, books, roster, tags, trigger=False):
    """Generate the two sides of each transfer from the recorded ordinary path."""
    pages = defaultdict(bytearray)
    for u, v in zip(route, route[1:]):
        label = tags[u]
        pages[str(u)].append(8*label+roster[u][0].index(v))
        pages[str(v)].append(8*label+3+roster[v][1].index(u))
        tags[v] |= label
        if trigger and label & 8:
            tags[v] |= SITES.get(v, 0)
    assert {u: w.hex() for u, w in pages.items()} == books


def unclipped(pages, roster):
    """Separate the instrument, preserving message bytes on both sides."""
    flight, clock = defaultdict(bytearray), defaultdict(bytearray)
    for h, word in pages.items():
        for op in bytes.fromhex(word):
            slot = op % 8
            assert slot < 6
            sender = int(h) if slot < 3 else roster[int(h)][1][slot-3]
            (clock if sender == 1 else flight)[h].append(op)
    return tuple({h: w.hex() for h, w in d.items()} for d in (flight, clock))


def check():
    forecast = json.loads((HERE / "forecast.json").read_bytes())["3"]
    old = PRE["load"](HERE / "books.json.gz")["3"]
    routes = LAB["read"]("3", old, forecast)
    eligible, _ = PRE["classify"](routes)
    paths = {h: routes[h] for h in eligible}
    lookup = dictionary(paths)
    lower_bound(lookup)
    fixed = unions(paths)
    raw = PRE["load"](HERE / "signals.json.gz")
    # Read every answer before looking up the identity of its trial.
    answers = {h: lookup[decoder(bytes.fromhex(r["clock"]["2"]))] for h, r in raw.items()}
    assert set(map(int, answers)) == set(eligible)
    _, roster, sink, _, _ = PRE["setup"](PRE["KEY"], 3, 96)
    direct = set()
    for name, row in raw.items():
        h = int(name)
        prep, path = paths[h]
        ordinary = old["trials"][name]
        assert strip(row["early_purchase"]) == row["purchase"] == ordinary["purchase"]
        assert strip(row["early"]) == strip(row["late"]) == strip(row["started"])
        assert strip(row["started"]) == row["silent"] == ordinary["release"]
        tags = Counter(SITES)
        verify_payload(prep, row["early_purchase"], roster, tags)
        verify_payload(path, row["early"], roster, tags)
        verify_payload(path, row["late"], roster, Counter(SITES))
        verify_payload(path, row["started"], roster, Counter({2: 8}), True)
        assert bytes.fromhex(row["early"]["2"])[1]//8 == sum(
            bit for u, bit in SITES.items() if u in fixed[h])
        assert LAB["tickets"](row["alone"], roster, sink)[1] == {1: 270}
        assert row["alone"]["2"] == "03"*90
        assert unclipped(row["clock"], roster) == (row["started"], row["alone"])
        bare = strip(row["started"])
        measured, _ = LAB["FREE"]["recorded_route"](2, bare, roster, sink)
        assert answers[name] == first(measured)
        direct.add(decoder(bytes.fromhex(row["clock"]["2"])))
    assert direct == lookup.keys() and len(direct) == 26
    assert len({a for a, _ in direct}) == 19 and len({b for _, b in direct}) == 7
    print(len(paths), "held readings,", len(direct), "different returns")
    return lookup


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
