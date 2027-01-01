"""Minimum dimensions for the joint reading of two entries and a terminal pair."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).resolve().with_name("memory.py")))
P = M["P"]
GRID = P["GRID"]
INPUTS = tuple(product(GRID, (0, 1)))
SLOTS = range(3)


def laws(table, paired):
    """Keep both the coarse outcome and the next-bit refinement."""
    weights = P["WEIGHTS"] if paired else dict.fromkeys(P["PAIR"], 1)
    size = sum(weights.values())
    assert size == (48 if paired else 16)
    coarse, refined = defaultdict(Counter), defaultdict(Counter)
    for i, ticket in product(INPUTS, P["PAIR"]):
        w, (y, bit) = table[i, ticket]
        assert len(w) >= 2 and w[0] < 3 and y in GRID and bit in (0, 1)
        prob = F(weights[ticket], size)
        coarse[i][w[:2], y] += prob
        refined[i][w[:2], y, bit] += prob
    for i in INPUTS:
        projected = Counter()
        for (word, y, _), p in refined[i].items():
            projected[word, y] += p
        assert projected == coarse[i] and sum(projected.values()) == 1
        for y in GRID:
            assert sum(p for (_, z), p in projected.items() if z == y) == F(
                P["count"](i[0], y, not paired), size
            )
    return coarse, refined


def exclusive(rows):
    support = defaultdict(set)
    for i, row in rows.items():
        for outcome, p in row.items():
            assert p > 0
            support[outcome].add(i)
    return {next(iter(s)) for s in support.values() if len(s) == 1}


def trine(rows, ids, word):
    """I and three planar unit directions separated by 120 degrees."""
    dot = [[F(1) if j == k else F(-1, 2) for k in SLOTS] for j in SLOTS]
    assert all(sum(row) == 0 for row in dot)
    # An effect c I + b n_j.sigma has eigenvalues c+b and c-b.
    total = F(0)
    vector = [F(0)] * 3
    for y in GRID:
        j = y[0]
        high = F(4 if y == ids[j][0] else 3, 16)
        low = F(1, 16)
        c = (high + 2 * low) / 3
        b = 2 * (high - low) / 3
        assert 0 <= b <= c
        total += c
        vector[j] += b
        for k, i in enumerate(ids):
            assert rows[i][word, y] == c + b * dot[j][k]
    assert total == 1 and len(set(vector)) == 1


def group_test(rows, ids, slot, paired):
    word = bytes((slot, (slot + 1) % 3))
    assert [x[0] for x, bit in ids] == list(SLOTS)
    assert all({v for v, y in rows[i]} == {word} for i in ids)
    # Conditional success on the three terminals named by these inputs.
    size = 48 if paired else 16
    matrix = [[size * rows[i][word, y] for y, bit in ids] for i in ids]
    assert matrix == (
        [[16, 4, 1], [4, 16, 4], [1, 4, 16]]
        if paired
        else [[4, 1, 1], [1, 4, 1], [1, 1, 4]]
    )
    assert all(row[j] > sum(row) - row[j] for j, row in enumerate(matrix))
    score = sum(row[j] / sum(row) for j, row in enumerate(matrix))
    if paired:
        assert score == F(46, 21)
        # Total variation errors strictly smaller leave a score above two.
        assert sum((16 - 48 * F(2, 69)) / sum(row) for row in matrix) == 2
    else:
        assert score == 2
        for j, row in enumerate(matrix):
            assert row[j] / sum(row) == F(2, 3)
            assert all(row[k] / row[j] == F(1, 4) for k in SLOTS if k != j)
        trine(rows, ids, word)


def check(table, paired):
    coarse, refined = laws(table, paired)
    assert exclusive(coarse) == {(x, 0) for x in GRID}
    assert len(exclusive(refined)) == 15
    long_rows = {i: row for i, row in refined.items() if i[1]}
    assert exclusive(long_rows) == set(long_rows)
    for x, y, bit in (
        ((0, 2), (0, 0), 1),
        ((1, 1), (1, 0), 1),
        ((2, 2), (2, 0), 0),
    ):
        assert {i for i, row in long_rows.items() if row[bytes((0, 1)), y, bit]} == {
            (x, 1)
        }

    groups = defaultdict(list)
    for i in INPUTS:
        if i[1]:
            (slot,) = {w[0] for w, y in coarse[i]}
            groups[slot].append(i)
    assert set(groups) == set(SLOTS)
    for slot, expected in enumerate(
        (((0, 2), (1, 1), (2, 2)), ((0, 1), (1, 0), (2, 1)), ((0, 0), (1, 2), (2, 0)))
    ):
        ids = sorted(groups[slot])
        assert ids == [(x, 1) for x in expected]
        group_test(coarse, ids, slot, paired)
    print(
        "paired" if paired else "independent",
        "| classical 18 | quantum",
        18 if paired else 15,
        "| with next bit 18",
    )


def main():
    table = M["table"]()
    assert set(table) == set(product(INPUTS, P["PAIR"]))
    for paired in (False, True):
        check(table, paired)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
