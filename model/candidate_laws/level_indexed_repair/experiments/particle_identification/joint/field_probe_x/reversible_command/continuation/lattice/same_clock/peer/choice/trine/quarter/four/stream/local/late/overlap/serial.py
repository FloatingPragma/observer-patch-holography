"""The exact information in repeated one-unit purchases at observer 0.

Use the tree recorded in late.json.gz. Fresh rooted hands here mean all cyclic
positions whose last arrows lead to collection. No distribution on them is
assumed. Wait for each purchase to clear. Keep 0's signed sequence, including
who paid whom. No hidden timing or accumulated peer marks enter the decoder.
"""

from collections import Counter
from gzip import decompress
from itertools import product
import json
from math import prod
from pathlib import Path
import sys

N = 22


def chart(path):
    rows = json.loads(decompress(path.read_bytes()))
    first = rows[0]
    ids = first["ids"] + [first["sink"]]
    assert len(set(ids)) == N + 1 and ids[0] == 0
    assert all(
        row["near"] == first["near"] and row["ids"] + [row["sink"]] == ids
        for row in rows
    )
    graph = [tuple(ids.index(j) for j in line) for line in first["near"]]
    assert len(graph) == N and all(len(line) == 3 for line in graph)
    assert graph[0] == (1, 11, 21)
    assert all(
        graph[v].count(i) == 1 for i, line in enumerate(graph) for v in line if v < N
    )
    seen = {0}
    for _ in graph:
        seen.update(j for i in list(seen) for j in graph[i] if j < N)
    assert len(seen) == N and sum(line.count(N) for line in graph) == N + 2
    return graph


def branch(graph, i, parent):
    """One visit from parent either returns to it or exits the working tree."""
    kids = {j: branch(graph, j, i) for j in graph[i] if j not in (parent, N)}
    states = []
    for hand in range(3):
        last = graph[i][hand - 1]
        for children in product(*(range(len(t[0])) for t in kids.values())):
            if last in kids and kids[last][0][children[list(kids).index(last)]]:
                continue  # The two last arrows would face one another.
            states.append((hand, children))
    index = {s: j for j, s in enumerate(states)}
    back = [graph[i][hand - 1] == parent for hand, _ in states]
    steps = []
    for hand, children in states:
        current = dict(zip(kids, children))
        while True:
            v = graph[i][hand]
            hand = (hand + 1) % 3
            if v in (parent, N):
                break
            ret, current[v] = kids[v][1][current[v]]
            if not ret:
                break
        steps.append((int(v == parent), index[hand, tuple(current.values())]))
    return back, steps


def analyze(tree, limit=274):
    """Classify each return stream and record maximum prefix exit counts."""
    back, steps = tree
    all_states = range(len(back))
    free = [j for j in all_states if not back[j]]
    populations = (all_states, free)
    labels = [0] * len(back)
    exits = [0] * len(back)
    maxima = [[0], [0]]
    shared = [{}, {}]
    depth = None
    for k in range(1, limit + 2):
        if depth is None:
            codes = {}
            refined = [
                codes.setdefault((bit, labels[nxt]), len(codes)) for bit, nxt in steps
            ]
            for r, pop in enumerate(populations):
                # Same previous prefix, now different at the kth return.
                first = {}
                p = max(
                    (
                        exits[j]
                        for j in pop
                        if first.setdefault(labels[j], refined[j]) != refined[j]
                    ),
                    default=-1,
                )
                if p >= 0:
                    shared[r][k] = p
            if refined == labels:
                depth = k - 1
                assert k not in shared[0]
            labels = refined
        exits = [1 - bit + exits[nxt] for bit, nxt in steps]
        for r, pop in enumerate(populations):
            maxima[r].append(max(exits[j] for j in pop))
    assert depth is not None and depth <= limit
    classes = [len({labels[j] for j in pop}) for pop in populations]
    count = [len(pop) for pop in populations]
    return count, classes, depth, maxima, shared, Counter(Counter(labels).values())


def whole(stats, hand, b):
    """Maximal purchase number of the first different return in branch b."""
    prior = (hand - 1) % 3
    shared = stats[b][4][b == prior]

    def cost(k, value):
        q = 3 * (k - 1) + (b - hand) % 3
        for j in range(3):
            if j != b:
                count = (q + 2 - (j - hand) % 3) // 3
                value += stats[j][3][j == prior][count]
        return value + 1

    return max(cost(k, p) for k, p in shared.items())


def witness(graph, hands):
    """Plain one-payment-at-a-time walk, independent of the branch decoder."""
    assert len(hands) == N
    for i, line in enumerate(graph):
        j = line[hands[i] - 1]
        assert j == N or graph[j][hands[j] - 1] != i
    words = []
    for _ in range(501):
        i = 0
        word = []
        while i != N:
            h = hands[i]
            v = graph[i][h]
            hands[i] = (h + 1) % 3
            if i == 0:
                word.append(h)
            if v == 0:
                word.append(3 + graph[0].index(i))
            i = v
        words.append(word)
    return words


def check(path):
    graph = chart(path)
    stats = [analyze(branch(graph, v, 0)) for v in graph[0]]
    assert [t[0] for t in stats] == [[17271, 9522], [16335, 9903], [3, 2]]
    assert [t[1] for t in stats] == [[17271, 9522], [10890, 6602], [3, 2]]
    assert [t[2] for t in stats] == [274, 174, 2]
    assert stats[1][5] == {1: 5445, 2: 5445}
    counts = [
        sum(
            prod(t[which][j == prior] for j, t in enumerate(stats))
            for prior in range(3)
        )
        for which in (0, 1)
    ]
    assert counts == [1543973319, 1029315546]
    bounds = [[whole(stats, h, b) for b in range(3)] for h in range(3)]
    assert bounds == [[500, 318, 3], [499, 318, 5], [501, 317, 4]], bounds
    a = witness(
        graph, [2, 1, 1, 1, 2, 0, 2, 2, 1, 1, 1, 1, 2, 0, 0, 0, 0, 2, 0, 0, 0, 1]
    )
    b = witness(
        graph, [2, 0, 0, 0, 2, 2, 1, 2, 0, 0, 0, 1, 2, 0, 0, 0, 0, 2, 0, 0, 0, 1]
    )
    assert a[:-1] == b[:-1] and sum(map(len, a[:-1])) == 1140
    assert a[-1] == [0, 3, 1, 4, 2] and b[-1] == [0]
    print("Rooted positions and serial classes", counts)
    print("Last possible separation by initial and tested door", bounds)
    print("After 500 identical purchases", a[-1], b[-1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).parent.parent / "late.json.gz"
    )
