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


def sample():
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
        if setting[1:] != [1, 3, 4]:
            continue
        level = setting[0]
        setup, _, (cs, rs), copy = second
        assert setup == setting and copy == words
        books = LAB["observed"](words, original[level], *setting)
        LAB["compare"](books, 1, 3, 4)
        marks = [((a, None, x), (b, None, y))
                 for a, b, (x, y) in ((C, B, cb), (C, S, cs), (R, S, rs))]
        yield level, books, TIMING["orders"](books, marks)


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
    assert min(weights) > 0
    for level, books, edges in sample():
        print(level, fit(books, edges))
