"""Bounds for a reusable timing code from the two earlier pairs of detector panels."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

TURNS = Path(__file__).resolve().parents[1] / "turns"


def load(name):
    return json.loads(gzip.decompress((TURNS / (name + ".json.gz")).read_bytes()))


def actions():
    # Read each panel separately. The detector basis is fixed by the opening.
    chamber = run_path(str(TURNS / "release_read.py"))
    block = load("release")["0/3"]

    def trial(i, letter, panel):
        case = block["cases"][f"{i}/{letter}/survey"]
        return chamber["hear"](block, case["books"], panel, True)

    small = []
    for panel in ((0, 1), (2, 4)):
        rows = [tuple(trial(i, c, panel) for i in range(8)) for c in ("", "U", "V")]
        assert rows[0] == tuple(range(8))
        small.append(tuple(rows[1:]))
    assert small[0] == small[1] == tuple(chamber["MOVES"][c] for c in "UV")

    stamps = run_path(str(TURNS / "coincidence.py"))["stamps"]
    book = load("three")
    plan = (TURNS / "THREE_PLAN.md").read_text(encoding="utf-8")
    inputs = [""] + plan.split("```text\n")[1].splitlines()[0].split()
    large = []
    for side in range(2):
        def answer(w):
            return stamps(book, book["forward"][w], side)

        index = {answer(w): i for i, w in enumerate(inputs)}
        assert len(index) == len(inputs) == 120
        large.append(tuple(tuple(index[answer(w+c)] for w in inputs) for c in "AB"))
    assert large[0] == large[1]
    return small[0], large[0]


def compose(g, h):
    return tuple(g[i] for i in h)


def order(g, identity):
    h = g
    for m in range(1, 121):
        if h == identity:
            return m
        h = compose(g, h)
    raise AssertionError("Unexpected order")


def orbit_bound(moves, size, largest_odd):
    identity = tuple(range(len(moves[0])))
    assert all(tuple(sorted(t)) == identity for t in moves)
    group = [identity]
    seen = {identity}
    for g in group:
        for t in moves:
            h = compose(t, g)
            if h not in seen:
                seen.add(h)
                group.append(h)
                assert len(group) <= size
    assert len(group) == size
    counts = Counter(order(g, identity) for g in group)
    assert counts[2] == 1 and counts[15] == 0
    z, = [g for g in group if g != identity and compose(g, g) == identity]
    assert all(i != j for i, j in enumerate(z))
    # A subgroup of order 15 would be cyclic. Check the surviving index
    # directly by permuting cosets and checking the kernel is trivial.
    a = next(g for g in group if order(g, identity) == largest_odd)
    subgroup = {identity}
    g = a
    while g != identity:
        subgroup.add(g)
        g = compose(a, g)
    cosets = {frozenset(compose(g, h) for h in subgroup) for g in group}
    assert len(cosets) == size // largest_odd
    assert {g for g in subgroup
            if all(frozenset(compose(g, x) for x in c) == c for c in cosets)} == {identity}
    return len(cosets), dict(sorted(counts.items()))


def sorting_control():
    # Compare one worker with ties, an order reversal and every intermediate case.
    for a, b in product(product(range(3), repeat=3), repeat=2):
        def cost(x, y):
            return sum((i-j)**2 for i, j in zip(x, y))

        loss = cost(a, b) - cost(sorted(a), sorted(b))
        reversal = any((a[i]-a[j])*(b[i]-b[j]) < 0 for i in range(3) for j in range(i))
        assert loss >= 0 and (loss > 0) == reversal


def check():
    sorting_control()
    small, large = actions()
    for trial, size, odd, minimum in ((small, 24, 3, 8), (large, 120, 5, 24)):
        bound, orders = orbit_bound(trial, size, odd)
        assert bound == minimum
        print(size, "actions, orders", orders, "minimum timing coordinates", bound)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
