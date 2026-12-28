"""Repeat the exploratory search for four switches on original, unmarked tickets."""

from graphlib import TopologicalSorter
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [
    str(LAW / "experiments/three_source"),
    str(LAW / "experiments/four_body_field"),
]
from acquire import cold_bank, settle
from books import working_books
from metric import read


def selection(seed):
    base = cold_bank(seed)
    end = settle(base, {0: 178})
    parents, tracks, _ = read(dict(books=working_books(base, end), sink=base.a.sink))
    stations = {e: u for u, track in tracks.items() for e in track}
    known = {u: 1 << u for u in tracks}
    payload = {}
    samples = set()
    for e in TopologicalSorter(parents).static_order():
        u = stations[e]
        if e[3]:
            known[u] |= payload[e[:3]]
            samples.add((u, known[u]))
        else:
            payload[e[:3]] = known[u]
    samples = sorted(samples)
    # Bitsets index observed (receiver, known sources) classes.
    hears = {
        u: sum(1 << i for i, (_, m) in enumerate(samples) if m & (1 << u))
        for u in tracks
    }
    outside = {
        u: sum(1 << i for i, (v, _) in enumerate(samples) if u != v) for u in tracks
    }
    best = 0
    first = None
    total = 0
    for quartet in combinations(sorted(tracks), 4):
        total += 1
        eligible = (1 << len(samples)) - 1
        for u in quartet:
            eligible &= outside[u]
        cells = [eligible]
        for u in quartet:
            yes = hears[u]
            cells = [x for c in cells for x in (c & yes, c & ~yes) if x]
        if len(cells) > best:
            best = len(cells)
            first = quartet
    return total, best, first


if __name__ == "__main__":
    train = selection(1879)
    second = selection(1901)
    assert train[:2] == (73815, 15) and second == (73815, 16, (17, 20, 31, 34))
    print(train, second)
