"""Check receipt enclosures without a quantum predictor. See RECEIPTS.md."""

from fractions import Fraction
from graphlib import TopologicalSorter
import gzip
import json
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TIMING = run_path(str(HERE / "timing.py"))
LAB = TIMING["LAB"]
CROSS = run_path(str(HERE / "cross.py"))
S, C, R, B = (LAB[k] for k in "SCRB")


def cases(special_only=False):
    original = {
        level: books
        for (level, _, _, _, q), books, _ in LAB["TRAIN"]["records"](True)
        if q == 31
    }
    raw = gzip.decompress((HERE / "contacts.json.gz").read_bytes())
    other = gzip.decompress((HERE / "cross.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LAB["DIGEST"]
    assert sha256(other).hexdigest() == CROSS["DIGEST"]
    for first, second in zip(json.loads(raw), json.loads(other), strict=True):
        setting, _, cb, words = first
        if special_only and setting[1:] != [1, 3, 4]:
            continue
        level = setting[0]
        setup, _, (cs, rs), copy = second
        assert setup == setting and copy == words
        books = LAB["observed"](words, original[level], *setting)
        LAB["compare"](books, *setting[1:])
        marks = [((a, None, x), (b, None, y))
                 for a, b, (x, y) in ((C, B, cb), (C, S, cs), (R, S, rs))]
        changed = {x for x in books if books[x] != original[level][x]}
        yield setting, books, TIMING["orders"](books, marks), changed


def sample():
    for setting, books, edges, _ in cases(special_only=True):
        yield setting[0], books, edges


def check_order(books, edges, c, s, r):
    """Compare affine dates as (constant, slope) for small positive epsilon."""
    steady = 3-c < s-2 and r == 6
    left = 2 if c == 1 and s == 3 else 1
    right = 2 if r == 4 else 1
    assert left+right <= 3
    shift = 0 if steady else 2
    period = (left+1+right, 2*shift)
    start = {S: ((0, 0), (left, shift), (left+1, shift))}
    t = start[S][s-2][0]
    start[C] = tuple((t+j-3, shift-1) for j in (1, 2, 3))
    start[R] = tuple((left+1+j-r, shift+1) for j in (4, 5, 6))

    anchors = {}
    for x, row in start.items():
        positions = [i for i, op in enumerate(books[x][:48], 1) if op >= 3]
        assert len(positions) == 24
        for n, i in enumerate(positions):
            k, j = divmod(n, 3)
            a, b = row[j]
            anchors[x, i] = a+k*period[0], b+k*period[1]

    verify_order(books, edges, anchors)
    return "steady" if steady else max(left, right)


def verify_order(books, edges, anchors):
    # Every pair of comparable anchors must be strictly ordered.
    # An unmarked vertex carries the latest anchor in its past.
    graph = {}
    for x, i, y, j in edges:
        graph.setdefault((y, j), []).append((x, i))
    latest = {}
    for node in TopologicalSorter(graph).static_order():
        prior = max((latest[p] for p in graph.get(node, ()) if latest[p] is not None),
                    default=None)
        if node in anchors:
            assert prior is None or anchors[node] > prior
            latest[node] = anchors[node]
        else:
            latest[node] = prior
    assert len(latest) == sum(map(len, books.values()))


def orders():
    """Native priorities, one special order and the other 17 on both panels."""
    results = {}
    for setting, books, edges, changed in cases():
        level, c, s, r = setting
        assert changed <= {C, S, R}
        if (c, s, r) == (1, 3, 4):
            assert changed == ({C, S, R} if level == 5 else set())
            result = "special"
        else:
            result = check_order(books, edges, c, s, r)
        results[level, c, s, r] = (result, not changed)
    return results


def bound():
    """Positive weighted sum of the five interior inequalities."""
    a = Fraction(5, 13)
    den = 13**3
    middle = den*(1-3*a**2-2*a**3)
    left = den*(2*a**2+a**3)
    right = den*(a**2+a**3)
    assert (middle, left, right) == (972, 775, 450)
    w = (0, 7, 9, 8, 5, 2, 0)
    return tuple(right*w[i-1]+left*w[i+1]-middle*w[i] for i in range(1, 6))


def fit(books, edges):
    """Actual payment links and a strict extension of the repeated receipt order."""
    for k in range(7):
        for x, i, y, j in ((S, 2, C, 1), (C, 5, S, 3), (S, 6, R, 4), (R, 9, S, 7)):
            assert (x, i+6*k, y, j+6*k) in edges
    assert len(books) == 85
    graph = TopologicalSorter()
    successors = {}
    for x, i, y, j in edges:
        graph.add((y, j), (x, i))
        successors.setdefault((x, i), []).append((y, j))
    dates = {}
    earliest = -sum(map(len, books.values()))
    anchors = {}
    # One example, p = 11/4 and d = 3/800. The rank order is
    # identical for every allowed p and d in RECEIPTS.md.
    for x, positions, ticks in (
        (S, (1, 3, 4), (0, 1606, 2194)),
        (C, (1, 2, 3), (3, 803, 1603)),
        (R, (4, 5, 6), (2197, 2997, 3797)),
    ):
        for k in range(8):
            assert [i+1 for i, t in enumerate(books[x][6*k:6*k+6]) if t >= 3] == list(positions)
            for i, tick in zip(positions, ticks, strict=True):
                anchors[x, i+6*k] = 100*(3800*k + tick)
    order = ((S, 1), (C, 1), (C, 2), (C, 3), (S, 3), (S, 4), (R, 4), (R, 5), (R, 6))
    ranks = [anchors[x, i+6*k] for k in range(8) for x, i in order]
    assert all(a < b for a, b in pairwise(ranks))
    # Same rank order, equal gaps at the first receipt of each run.
    times_by_rank = (0, 1, 2, 3, 5, 6, 7, 8, 9)
    alternative = {rank: 10*(i//9)+times_by_rank[i % 9] for i, rank in enumerate(ranks)}
    assert all(a < b for a, b in pairwise(alternative.values()))
    for reader in (S, C, R):
        starts = [alternative[anchors[reader, i+1]]
                  for i, op in enumerate(books[reader][:48])
                  if op >= 3 and (not i or books[reader][i-1] < 3)]
        assert {b-a for a, b in pairwise(starts)} == {5 if reader == S else 10}
        times = sorted(t for (x, i), t in anchors.items() if x == reader)
        gaps = [b-a for a, b in pairwise(times)]
        assert all(4*max(a, b) <= 11*min(a, b) for a, b in pairwise(gaps))
    for node in graph.static_order():
        when = dates.get(node, earliest)
        if node in anchors:
            assert when <= anchors[node], (node, when, anchors[node])
            when = anchors[node]
        dates[node] = when
        for child in successors.get(node, []):
            dates[child] = max(dates.get(child, earliest), when+1)
    assert all(dates[x, i] < dates[y, j] for x, i, y, j in edges)
    assert all(dates[node] == t for node, t in anchors.items())
    assert len(dates) == sum(map(len, books.values()))
    return len(dates)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    weights = bound()
    print(weights)
    print(orders())
    assert min(weights) > 0
    for level, books, edges in sample():
        print(level, fit(books, edges))
