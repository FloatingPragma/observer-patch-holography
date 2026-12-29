"""Bound the integral grant quotient with two exact minors, in two door frames."""

import gzip
import json
from math import gcd
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
local = runpy.run_path(str(HERE.parent / "check.py"))
contacts, working = local["contacts"], local["working"]
L, R = local["L"], local["R"]


def neighbourhood(radius):
    ball = front = {L, R}
    for _ in range(radius):
        front = {v for u in front for v in contacts(u) if working(v)} - ball
        ball = ball | front
    adjacent = {v for u in ball for v in contacts(u)}
    checks = ball | {v for v in adjacent if working(v)}
    assert checks.isdisjoint(u ^ 1 for u in checks)
    return ball, checks, adjacent - checks


def order(vertices, orientation):
    """Choose a sparse elimination order only. All equations use actual doors."""
    frame = {L: (0, 0, orientation)}
    todo = [L]
    while todo:
        u = todo.pop()
        x, y, h = frame[u]
        for k, v in enumerate(contacts(u)):
            if v not in vertices:
                continue
            d = (k - h) % 3
            f = 1 if u % 2 == 0 else -1
            label = (x + f * (d == 1), y + f * (d == 2), (contacts(v).index(u) - d) % 3)
            if v in frame:
                assert frame[v] == label
            else:
                frame[v] = label
                todo.append(v)
    index = {(u % 2, x, y): u for u, (x, y, _) in frame.items()}
    assert len(index) == len(frame) == len(vertices)
    for (lane, x, y) in sorted(index, key=lambda a: (a[1], -a[0], a[2])):
        u = index[lane, x, y]
        yield u, index.get((1 - lane, x - lane, y))


def eliminate(ball, checks, holes, orientation):
    forms = {}
    free = []

    def relation(u, omit=None):
        row = {k: 3 * v for k, v in forms.get(u, {}).items()}
        assert u not in ball or u in forms
        for t in contacts(u):
            if t != omit and t in ball:
                for k, v in forms[t].items():
                    row[k] = row.get(k, 0) - v
        return {k: v for k, v in row.items() if v}

    for u, j in order(checks | holes, orientation):
        if u not in ball:
            continue
        assert j in contacts(u)
        if j in holes:
            forms[u] = {len(free): 1}
            free.append(u)
        else:
            assert j in checks and contacts(j).count(u) == 1
            forms[u] = relation(j, omit=u)
    assert forms.keys() == ball
    rows = []
    for u in sorted(checks):
        row = relation(u)
        if row:
            rows.append([row.get(i, 0) for i in range(len(free))])
    return rows, free


def choose(rows, p, column):
    # Modular arithmetic selects rows only. Compute each determinant on the
    # original integers. For p=3 reveal a multiple of 3 before selecting.
    pivots = {}
    sequence = rows if p == 2 else rows[::-1]
    for row in sorted(sequence, key=lambda r: max(map(abs, r))):
        v = row.copy()
        if column and p == 3:
            j = next(i for i, x in enumerate(column) if x)
            x, rem = divmod(sum(a*b for a, b in zip(row, column, strict=True)), 3)
            assert rem == 0
            v[j] = x
        v = [x % p for x in v]
        while any(v):
            k = next(i for i, x in enumerate(v) if x)
            if k not in pivots:
                pivots[k] = (row, [v[k] * x % p for x in v])
                break
            v = [(x - v[k] * y) % p for x, y in zip(v, pivots[k][1], strict=True)]
        if len(pivots) == len(row):
            return [pivots[k][0] for k in range(len(row))]
    raise AssertionError("No full minor selected")


def determinant(matrix):
    """Absolute determinant by fraction-free elimination."""
    a = [row.copy() for row in matrix]
    n = len(a)
    assert n and all(len(row) == n for row in a)
    previous = 1
    for i in range(n - 1):
        k = next(j for j in range(i, n) if a[j][i])
        a[i], a[k] = a[k], a[i]
        pivot = a[i][i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                x = pivot * a[j][k] - a[j][i] * a[i][k]
                a[j][k], rem = divmod(x, previous)
                assert not rem
        previous = pivot
    return abs(a[-1][-1])


def main():
    with gzip.open(HERE.parents[1] / "books.json.gz", "rt") as f:
        q, _ = local["calibrate"](json.load(f))
    assert q[32676866] == 1 and not ({L, R} & q.keys())
    assert q.keys() <= neighbourhood(21)[0]
    for radius, expected in ((20, (657, 62, 4)), (94, (13476, 284, 54))):
        ball, checks, holes = neighbourhood(radius)
        assert (len(ball), len(checks - ball), len(holes)) == expected
        if radius == 94:
            assert all(sum(q.get(v, 0) for v in contacts(u)) % 3 == 0 for u in checks)
        for orientation in (0, 1):
            rows, free = eliminate(ball, checks, holes, orientation)
            column = [q.get(u, 0) for u in free] if radius == 94 else []
            d, e = (determinant(choose(rows, p, column)) for p in (2, 3))
            assert d and e and gcd(d, e) == (3 if radius == 94 else 1)
            print(radius, orientation, len(free), len(rows), d.bit_length(), e.bit_length(), gcd(d, e))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
