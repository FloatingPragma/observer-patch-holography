"""Identify the contact operator from one scalar per named worker."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path


SOLVE = run_path(str(Path(__file__).resolve().parents[1] / "period.py"))["solve"]


def rows(turns, deposits):
    """Only scalars. No lane, station name, input slot or prior graph."""
    assert len(turns) == len(deposits)
    n = len(turns)
    by_sum = defaultdict(list)
    for k in range(4):
        for row in combinations(range(n), k):
            by_sum[sum(turns[v] for v in row)].append(row)
    return [[row for row in by_sum[3*t-f] if u not in row]
            for u, (t, f) in enumerate(zip(turns, deposits, strict=True))]


def reciprocal(choices):
    """Remove a row when some other worker cannot agree with it."""
    sizes = []
    while True:
        if not all(choices):
            raise ValueError("No compatible working contacts")
        sizes.append(sum(len(c) == 1 for c in choices))
        other = [[r for r in candidates
                  if all(any((u in s) == (v in r) for s in choices[v])
                         for v in range(len(choices)) if u != v)]
                 for u, candidates in enumerate(choices)]
        if other == choices:
            return sizes, choices
        choices = other


def identify(turns, deposits):
    sizes, choices = reciprocal(rows(turns, deposits))
    if sizes[-1] != len(turns):
        raise ValueError("Ambiguous after reciprocal elimination")
    return sizes, [r for (r,) in choices]


def distances(graph, u):
    d = [None]*len(graph)
    d[u] = 0
    queue = [u]
    for v in queue:
        for w in graph[v]:
            if d[w] is None:
                d[w] = d[v]+1
                queue.append(w)
    assert None not in d
    return d


def response(graph, deposits):
    matrix = [[3*(u == v)-row.count(v) for v in range(len(graph))]
              for u, row in enumerate(graph)]
    t = SOLVE(matrix, deposits)
    assert all(x.denominator == 1 for x in t)
    return list(map(int, t))


def forecast(turns, deposits):
    sizes, graph = identify(turns, deposits)
    distance = [distances(graph, u) for u in range(len(graph))]
    uniform = [12]*len(graph)
    covered = [3+8*(3-len(row)) for row in graph]
    thin = [3]*len(graph)
    runs = []
    for supply in (uniform, covered, thin):
        t = response(graph, supply)
        runs.append(dict(grants=supply, turns=t, credits=[3*a-b for a, b in zip(t, supply, strict=True)]))
    return dict(sizes=sizes, graph=[list(r) for r in graph], distance=distance, pulses=runs)
