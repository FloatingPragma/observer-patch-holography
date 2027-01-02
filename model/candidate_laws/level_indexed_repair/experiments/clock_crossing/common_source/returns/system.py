"""Identify the time freedom of directed propagation from ticket matches."""

from collections import defaultdict, deque
from math import gcd


def network(books):
    """Match both signatures. Omit leading issues and their comparisons."""
    size = len(books)
    edges = []
    labels = set()
    taken = 0
    for u, (_, got, sent) in enumerate(books):
        taken += len(got)
        for key, (credit, payload) in sent.items():
            v = key[1]
            if v >= size:
                continue
            end, carried = books[v][1][key]
            assert u == key[0] and carried == payload
            assert u % 2 != v % 2
            taken -= 1
            if credit:
                edges.append(((u, credit), (v, end)))
                labels.add((u, v))
    assert taken == 0
    return edges, sorted(labels)


def connected(size, labels):
    seen = {0}
    while True:
        extra = {v for u, v in labels if u in seen} | {u for u, v in labels if v in seen}
        if extra <= seen:
            return len(seen) == size
        seen.update(extra)


def forest(books):
    edges, labels = network(books)
    assert connected(len(books), labels)
    index = {x: i+1 for i, x in enumerate(labels)}
    graph = {(u, credit): [] for u, (groups, _, _) in enumerate(books) for credit, _ in groups}
    for a, b in edges:
        k = index[a[0], b[0]]
        graph[a].append((b, k))
        graph[b].append((a, -k))
    # A signed path uses positive indices forward, negative backward.
    paths, component, height = {}, {}, {}
    for start in graph:
        if start in paths:
            continue
        paths[start] = ()
        height[start] = 0
        component[start] = start
        todo = deque([start])
        while todo:
            u = todo.popleft()
            for v, k in graph[u]:
                step = 1 if k > 0 else -1
                if v not in paths:
                    component[v] = start
                    height[v] = height[u]+step
                    paths[v] = (*paths[u], k)
                    todo.append(v)
                assert height[v]-height[u] == step
    return edges, labels, index, graph, paths, component, height


def add(basis, values):
    """Fraction-free elimination. Rescale each new integer row by its content."""
    row = {k: v for k, v in values.items() if v}
    while row:
        pivot = min(row)
        a = row[pivot]
        if pivot not in basis:
            factor = gcd(*row.values())*(1 if a > 0 else -1)
            basis[pivot] = {k: v//factor for k, v in row.items()}
            return
        other = basis[pivot]
        b = other[pivot]
        divisor = gcd(a, b)
        left, right = b//divisor, a//divisor
        if left != 1:
            row = {k: v*left for k, v in row.items()}
        for k, v in other.items():
            if (value := row.get(k, 0)-right*v):
                row[k] = value
            else:
                row.pop(k, None)


def measure(size, system):
    edges, labels, index, graph, paths, _, _ = system
    upper = len(labels)-size
    basis = {}
    # Short walks give sparse pivots. A full rank certificate needs only
    # a subset of the walks, but a deficient rank needs every one.
    for a, b in sorted(edges, key=lambda e: len(paths[e[0]])+len(paths[e[1]])):
        k = index[a[0], b[0]]
        if paths[b] == (*paths[a], k) or paths[a] == (*paths[b], -k):
            continue
        row = defaultdict(int)
        row[k] += 1
        for sign, path in ((1, paths[a]), (-1, paths[b])):
            for value in path:
                row[abs(value)] += sign if value > 0 else -sign
        assert sum(row.values()) == 0
        add(basis, row)
        if len(basis) == upper:
            break
    returns = set()
    for a, b in edges:
        if any(k > 0 and v[0] == a[0] for v, k in graph[b]):
            returns.add((a[0], b[0]))
    return len(basis), upper, returns
