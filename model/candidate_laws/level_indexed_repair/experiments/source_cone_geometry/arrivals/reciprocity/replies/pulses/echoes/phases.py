"""An explicit clock through 715 steps and an obstruction at the next one."""

import gzip
from fractions import Fraction
from graphlib import CycleError, TopologicalSorter
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "winding.py"))
B, T, R, G = (W[name] for name in ("B", "T", "R", "G"))
PIN = "87db93d06ff5c6b7c5ea71a0fd0ca69f451f65bedadcce66697ebed9101ace35"


def dates(n):
    """Integer dates in 138ths of one credit. Each list gives the successive gaps."""
    a = 9*[1, 825, 1, 1, 274]+60*[1, 825]+[1, 1, 274]
    b = [1, 825, 1, 825]+a[:161]
    assert (len(a), len(b)) == (168, 165)
    assert (sum(a), sum(b)) == (138*433, 138*431)
    return (list(accumulate((a[i % 168] for i in range(n)), initial=1651)),
            list(accumulate((b[j % 165] for j in range(n)), initial=0)))


def slack(a, b):
    """Least remaining time on a local step or a seven-contact transfer."""
    return min(y-x for source, target, step in
               ((a, a, 1), (b, b, 1), (a, b, 4), (b, a, 3))
               for x, y in zip(source, target[step:]))


def certificate(books, shared, marks, n):
    """Match both legs of every inequality from the individual issues and receipts."""
    dispatch, incoming = T["index"](books, W["ZERO"]+1+n)
    main = G["MAIN"]

    def reach(leg, start):
        i = W["ZERO"]+start
        _, end, waits, _ = T["follow"](leg, i, dispatch, incoming, shared)
        assert not any(waits)
        return marks[leg[-1]][next(iter(dispatch[leg[-1]][end].values()))]

    def compare(i, cycles):
        j = reach(main, i)
        end = reach(main[::-1], j+cycles*165)
        assert j == i+4 and end == i+7+cycles*165 <= n
        return end

    # The first comparison forces A[163] - A[0] above 425.
    assert compare(0, 4) == 163+3*168
    low = 4*431-3*433
    last, high, edges = 0, 0, 2
    four = list(range(5, 46, 5))
    if n == 716:
        four.append(49)
    elif n == 720:
        four.extend((50, 53))
    for k, starts in ((4, four), (3, range(four[-1]+2, 164, 2))):
        for i in starts:
            earlier = compare(i, k)-k*168
            assert 0 <= earlier <= last < i
            last = i
            high += k*(433-431)
            edges += 2
    assert last == 163
    return low, high, edges


def boundary(n, a, b):
    """Certify a closed endpoint by weak dates and a cycle of tight comparisons."""
    sizes, totals = (168, 165), (a, b)

    def point(side, i):
        turns, phase = divmod(i, sizes[side])
        return side*168+phase, turns*totals[side]

    edges = set()
    for x, y, step in ((0, 0, 1), (1, 1, 1), (0, 1, 4), (1, 0, 3)):
        for i in range(n+1-step):
            u, before = point(x, i)
            v, after = point(y, i+step)
            edges.add((u, v, before-after))
    size = sum(sizes)
    potential = [0]*size
    for _ in range(size):
        changed = False
        for u, v, cost in edges:
            if potential[v] < potential[u]+cost:
                potential[v] = potential[u]+cost
                changed = True
        if not changed:
            break

    def date(side, i):
        vertex, shift = point(side, i)
        return potential[vertex]+shift

    assert slack(*([date(x, i) for i in range(n+1)] for x in (0, 1))) == 0
    tight = TopologicalSorter()
    for u, v, cost in edges:
        assert potential[v] >= potential[u]+cost
        if potential[v] == potential[u]+cost:
            tight.add(v, u)
    try:
        tight.prepare()
    except CycleError as error:
        cycle = error.args[1]
        assert cycle[0] == cycle[-1]
        assert all((u, v, potential[v]-potential[u]) in edges
                   for u, v in zip(cycle, cycle[1:]))
        return Fraction(b, a)
    raise AssertionError("The zero sum cycle is missing")


def check():
    raw = (HERE / "phases.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    rows = json.loads(gzip.decompress(raw))
    assert [(r["seed"], r["reverse"]) for r in rows] == [(57241, False), (57241, True)]
    results = []
    for row in rows:
        books, shared = R["tickets"](row, row)
        marks = {u: W["verify"](books[u], u, 720)[0] for u in G["ENDS"]}
        lower, upper = B["precedence"](books, shared, marks)
        assert lower == [(i, i+4) for i in range(717)]
        assert upper == [(j+3, j) for j in range(718)]
        for n in (715, 716, 720):
            results.append(certificate(books, shared, marks, n))
        assert slack(*dates(715)) == 1
        # The control gives each full cycle its measured number of local steps.
        assert slack(list(range(721)), list(range(721))) == 1
    for n, low, high in ((715, (525, 509), (217, 216)),
                         (716, (525, 509), (215, 214)),
                         (720, (427, 414), (213, 212))):
        assert boundary(n, *low) < Fraction(165, 168) < boundary(n, *high)
    return results


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
