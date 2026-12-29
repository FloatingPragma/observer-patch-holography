"""Test a volume clock without assigning a rate to any receiver."""

from collections import defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path
import runpy

BOOKS = runpy.run_path(str(Path(__file__).with_name("books.py")))
SCALE = 10**8
CUTS = range(1, 14)


def direct(data, origin):
    """Match the two raw books by ordinal. Collapse issues onto prior receipts."""
    prior, incoming, issues = {}, {}, {}
    children = defaultdict(list)

    def decode(u):
        if u in incoming:
            return
        outgoing, order, word = data["books"][str(u)]
        received = incoming[u] = []
        sent = issues[u] = defaultdict(list)
        counts = defaultdict(int)
        for byte in bytes.fromhex(word):
            mark, door = divmod(byte, 8)
            assert door < 6
            if door < 3:
                sent[outgoing[door]].append((len(received), mark))
            else:
                peer = order[door-3]
                received.append((peer, counts[peer], mark))
                counts[peer] += 1

    def ancestors(k):
        queue = [(origin, 3*k)]
        found = set()
        while queue:
            event = u, n = queue.pop()
            if event in found:
                continue
            found.add(event)
            if event not in prior:
                decode(u)
                v, j, mark = incoming[u][n-1]
                decode(v)
                m, carried = issues[v][u][j]
                assert mark == carried
                prior[event] = [(x, y) for x, y in ((u, n-1), (v, m)) if y]
                for parent in prior[event]:
                    children[parent].append(event)
            queue.extend(prior[event])
        return found

    past = {j: ancestors(j) for j in CUTS}
    future = {}
    for i in CUTS:
        future[i] = {(origin, 3*i)}
        queue = list(future[i])
        while queue:
            for v in children[queue.pop()]:
                if v not in future[i]:
                    future[i].add(v)
                    queue.append(v)
    return past, future


def counts(data):
    origin = data["mounting"]["origin"]
    past, future = direct(data, origin)
    book = BOOKS["Books"](data)
    result = {}
    for j in CUTS:
        end = book.past(origin, 3*j)
        assert past[j] == {(v, k) for v, n in end.items() for k in range(1, n+1)}
        stamps = {r: book.stamp(origin, *r) for r in past[j]}
        for i in range(1, j):
            row = past[j] & future[i]
            assert row == {r for r in past[j] if stamps[r] >= 3*i}
            assert {(origin, 3*i), (origin, 3*j)} <= row
            result[i, j] = len(row)-2
    return result


def error_bound(histogram, minimum, tips, upper):
    """Outward bounds for the optimum over superadditive separations only."""
    base, path = {}, {}
    for (i, j), n in sorted(histogram.items(), key=lambda p: p[0][1]-p[0][0]):
        if j-i < minimum:
            continue
        volume = n+tips
        assert volume > 0
        floor = isqrt(isqrt(volume*SCALE**4))
        assert floor**4 <= volume*SCALE**4 < (floor+1)**4
        base[i, j] = volume*SCALE**4
        path[i, j] = max([floor+int(upper)] +
                         [path[i, k]+path[k, j]
                          for k in range(i+minimum, j-minimum+1)])
    ratio = max(Fraction(distance**4, base[pair]) for pair, distance in path.items())
    ratio = max(ratio, Fraction(1))
    return (ratio-1)/(ratio+1)


def check(key):
    rows = counts(BOOKS["load"](key))
    assert len(rows) == 78
    errors = []
    for minimum in (6, 3, 1):
        for tips in (0, 1, 2):
            lo, hi = (error_bound(rows, minimum, tips, flag) for flag in (False, True))
            assert 0 < hi-lo < Fraction(1, 10**6)
            if tips == 0:
                errors.append((lo, hi))
    whole, left, right = rows[1, 13], rows[1, 7], rows[7, 13]
    # Even granting both tips to the large interval and neither to its parts.
    assert 16*min(left, right) > whole+2
    return (whole, left, right), errors


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name in ("3", "reverse", "2", "4", "202", "thin"):
        readings, errors = check(name)
        print(name, readings, [(round(float(lo), 7), round(float(hi), 7))
                               for lo, hi in errors])
