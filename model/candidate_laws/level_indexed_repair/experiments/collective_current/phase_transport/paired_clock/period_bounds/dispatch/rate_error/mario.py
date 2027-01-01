"""Test the two proposed schedules against every reader on the original contact panels."""
from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "check.py"))
M = run_path(str(HERE.parents[2] / "three_axes/contacts/timing.py"))
B, Z = M["B"], D["A"]["C"]["Z"]


def witness(books, edges, cycle, issues, error, *, equal=False):
    """Check simultaneous limiting dates for all operations in all 85 books."""
    # Sixteenths of a scale unit. Keep both exceptional steps from the original fit.
    steps = {x: 16*(75 if not equal and x in {(-5, -4), (-5, -3)} else 74) for x in books}
    assert steps[B] == steps[Z] == 16*74
    graph, earlier = TopologicalSorter(), {}
    for x, i, y, j in edges:
        graph.add((y, j), (x, i))
        earlier.setdefault((y, j), []).append((x, i))
    dates = {}
    for x, row in books.items():
        credit = 0
        for i, op in enumerate(row, 1):
            credit += int(op >= 3)
            if x == B and cycle:
                if op >= 3 or issues:
                    gaps = (cycle-8, 4, 1, 1, 1, 1)
                    turns = cycle*((i-1)//6) + sum(gaps[:(i-1) % 6])
                    dates[x, i] = 3*steps[x]*turns//cycle, 0
            elif op >= 3:
                dates[x, i] = steps[x]*credit, steps[x]
    source, order = {}, list(graph.static_order())
    assert len(order) == sum(map(len, books.values()))
    den, num = error.denominator, error.numerator
    required = {}
    for node in order:
        x = node[0]
        latest = {}
        for src in earlier.get(node, []):
            for y, lower in source[src].items():
                latest[y] = max(latest.get(y, lower), lower)
        if node in dates:
            t, scale = dates[node]
            for y, lower in latest.items():
                if x == y:
                    continue
                limit = lower - (den*t + num*scale)
                required[y, x] = max(required.get((y, x), limit), limit)
            latest[x] = den*t - num*scale
        source[node] = latest
    names = sorted(books)
    assert len(names) == 85
    assert D["offsets"]({(names.index(x), names.index(y)): w
                         for (x, y), w in required.items()})
    b = [t for (x, i), (t, _) in dates.items() if x == B]
    assert all(i < j for i, j in zip(b, b[1:]))


def check():
    result = {}
    cost = M["LAB"]["cost"]
    for (level, _, _, _, mask), books, marks in M["LAB"]["TRAIN"]["records"](True):
        if level != 202 or mask not in (15, 31):
            continue
        edges = M["orders"](books, marks)
        _, paid = D["A"]["L"]["LEDGER"](books)
        for k in (0, 6):
            assert paid[B, 5+k] == (Z, 3+k)
            assert paid[Z, 8+k] == (B, 7+k)
            assert tuple(i for i in range(1, 7) if books[Z][k+i-1] >= 3) == (3, 5, 6)
            assert tuple(i for i in range(1, 7) if books[B][k+i-1] >= 3) == (1, 2, 3)
            assert len(set(books[Z][k+2:k+8])) == 6
            assert len(set(books[B][k+2:k+5])) == 3
        witness(books, edges, 0, False, F(145, 298))
        for n in (12, 16):
            widths = F(12, n), F(6, n)
            floors = tuple(1-w/2 for w in widths)
            for fixed, low in zip((False, True), floors, strict=True):
                witness(books, edges, n, fixed, low)
                witness(books, edges, n, fixed, low, equal=True)
            pair = 3*(cost(3)+cost(6))/widths[0]
            other = 3*cost(6)/widths[1]
            result[mask, n] = (*floors, pair, other)
    assert result == {(mask, n): expected for mask in (15, 31) for n, expected in (
        (12, (F(1, 2), F(3, 4), F(33, 4), F(25, 2))),
        (16, (F(5, 8), F(13, 16), 11, F(50, 3))))}
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
