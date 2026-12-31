"""Identify the shape of an affine-transfer clock from three matched reports at a time."""

from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "local.py"))
Q = L["Q"]
N = 3*Q


def learn(cohorts):
    """Use only the order of the three raw words at each matched comparison."""
    successor = [{}, {}, {}]
    for reverse, extra, readings in cohorts:
        if reverse or len(extra) > 1:
            continue
        for first, later in zip(readings, readings[1:]):
            for graph, a, b in zip(successor, first, later):
                assert graph.setdefault(a, b) == b
    cycles = []
    for graph in successor:
        start = word = min(graph)
        index = {}
        while word not in index:
            index[word] = len(index)
            word = graph[word]
        assert word == start and len(index) == len(graph) == Q
        cycles.append(index)
    return cycles


def positions(cycles, reports):
    return [tuple(index[w] for w, index in zip(words, cycles)) for words in reports]


def graph(groups):
    edges = [set() for _ in range(N)]
    for readings in groups:
        for start, middle, end in zip(readings, readings[1:], readings[2:]):
            assert all((b-a) % Q == (c-b) % Q == 1 for a, b, c in zip(start, middle, end))
            for u, v in combinations([i*Q+x for i, x in enumerate(start)], 2):
                edges[u].add(v)
                edges[v].add(u)
    return edges


def distances(edges, start):
    distance = {start: 0}
    queue = [start]
    for u in queue:
        for v in edges[u]:
            if v not in distance:
                queue.append(v)
                distance[v] = distance[u]+1
    return distance


def components(edges):
    todo = set(range(N))
    sizes = []
    while todo:
        seen = distances(edges, next(iter(todo)))
        todo.difference_update(seen)
        sizes.append(len(seen))
    return sorted(sizes)


def audit(cohorts):
    cycles = learn(cohorts)
    train = {s: positions(cycles, groups) for reverse, s, groups in cohorts
             if not reverse and len(s) <= 1}
    assert len(train) == 16
    blank = components(graph([train[()]]))
    assert blank == [1]*24+[3]*136
    full = graph(train.values())
    assert components(full) == [N]
    diameter = max(max(distances(full, start).values()) for start in range(N))
    small = next(choices for choices in combinations(train, 3)
                 if components(graph(train[x] for x in choices)) == [N])
    # Relearn the cycles from the witness itself. Check minimality by
    # looking for a pair that ever covers every step.
    assert learn([r for r in cohorts if not r[0] and r[1] in small]) == cycles
    used = [{i*Q+x for group in rows[:-1] for i, x in enumerate(group)} for rows in train.values()]
    assert all(len(a | b) < N for a, b in combinations(used, 2))
    tests, common = 0, 0
    for reverse, extra, readings in cohorts:
        if not reverse and extra in train:
            continue
        readings = positions(cycles, readings)
        first, second = readings[:2]
        assert all((b-a) % Q == 1 for a, b in zip(first, second))
        for i, report in enumerate(readings[2:], 2):
            a, b, c = ((x-y) % Q for x, y in zip(report, first))
            assert i == a == b == c
            if len(extra) == 3:
                common += 1
            else:
                tests += 1
    return diameter, small, tests, common


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    rows = []
    L["check"](rows)
    print(audit(rows))
