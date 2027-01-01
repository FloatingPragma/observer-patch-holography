"""Identify a conserved change of preparation from two reports with the same commissioning."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three.py"))
R = T["R"]
G, H, Q = T["G"], T["H"], T["Q"]


def changes():
    # Key by the differences between channels. Date and phase origins drop out.
    table = {(0, 0): ((), (0, 0, 0))}
    for x, y in permutations(G["SITES"], 2):
        lead = tuple(u-v for u, v in zip(T["delays"]((x,)), T["delays"]((y,))))
        key = T["relative"](lead)
        assert key not in table
        table[key] = (x, y), lead
    assert len(table) == 211
    return table


def diff(first, second):
    return tuple((b-a)*H % Q for a, b in zip(first, second))


def read(first, later, table):
    delta = diff(first, later)
    change, lead = table[T["relative"](delta)]
    gap, = {(x-y) % Q for x, y in zip(delta, lead)}
    return gap, change


def messages(row, trial):
    books, shared = R["tickets"](row, trial)
    for view in T["appointments"](books, shared):
        yield tuple(T["ramp"](view[k]) for k in G["INPUTS"])


def check():
    table = changes()
    counts = Counter()
    seen = set()
    for row in T["load"]():
        archive = {}
        for trial in row["trials"]:
            stream = list(messages(row, trial))
            for gap, report in enumerate(stream):
                assert read(stream[0], report, table) == (gap, ())
                counts["same"] += 1
            archive[tuple(trial["extra"])] = stream
        for a, b in permutations(archive, 2):
            removed, added = Counter(a)-Counter(b), Counter(b)-Counter(a)
            if sum(removed.values()) != 1 or sum(added.values()) != 1:
                continue
            change = next(iter(removed)), next(iter(added))
            for gap, report in enumerate(archive[b]):
                assert read(archive[a][0], report, table) == (gap, change)
                seen.add(change)
                counts["changed"] += 1
        if not row["reverse"]:
            # Allow the total to differ. Removing two grants and adding one
            # then have exactly the same change of readings a ticket apart.
            x, y, z = G["HEADS"]
            for j in range(len(G["TICKETS"])-1):
                assert diff(archive[x, y][0], archive[()][j]) == diff(archive[()][0], archive[z,][j+1])
                counts["alias"] += 1
    assert len(seen) == 210
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
