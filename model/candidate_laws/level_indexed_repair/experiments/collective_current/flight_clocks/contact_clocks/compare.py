"""Exact interval ratios from matched tickets. No service counters or common tick."""

from bisect import bisect_left
from collections import defaultdict, deque
from fractions import Fraction
from itertools import groupby
from math import gcd


def links(books, listener, cutoff):
    """Match by directed ordinal. Keep even the undated offers in wire order."""
    sent, received = defaultdict(list), defaultdict(list)
    marks = {}
    for h, row in books.items():
        n = credit = 0
        for issue, group in groupby(row, key=lambda x: x[0]):
            if not issue:
                n += 1
            for i, (_, other) in enumerate(group):
                if not issue:
                    credit += 1
                    if h == listener:
                        marks[credit] = h, n
                    if other is not None:
                        received[other, h].append((h, n))
                elif other is not None:
                    sent[h, other].append((h, n) if n and i < 3 else None)

    graph = defaultdict(list)
    streams = {}
    for wire in sorted(sent.keys() | received.keys()):
        src, dst = wire
        m, k = len(sent[wire]), len(received[wire])
        if cutoff and dst == listener:
            assert k <= m
            streams[src] = sent[wire]
        elif cutoff and src == listener:
            assert m <= k
        else:
            assert m == k
        for u, v in zip(sent[wire], received[wire]):
            if u is not None:
                graph[u].append((v, wire, 1))
                graph[v].append((u, wire, -1))
    return graph, streams, marks


def step(path, wire, sign):
    result = path.copy()
    result[wire] = result.get(wire, 0) + sign
    if not result[wire]:
        del result[wire]
    return result


def combine(p, a, q, b):
    """Sparse integer combination a*p + b*q."""
    v = {k: w * a for k, w in p.items() if a}
    for k, w in q.items():
        v[k] = v.get(k, 0) + b * w
        if not v[k]:
            del v[k]
    return v


def reduce_row(basis, v):
    """Return w, d with d*v = w modulo the measured circuit relations."""
    d = 1
    for k in sorted(basis, reverse=True):
        if k not in v:
            continue
        row = basis[k]
        factor = row[k]
        v = combine(v, factor, row, -v[k])
        d *= factor
        if d != 1:
            common = gcd(d, *v.values())
            v = {j: w // common for j, w in v.items()}
            d //= common
    return v, d


def calibrate(graph, limit=8):
    """Collect delay identities on the early part of each private book."""
    basis = {}
    paths = {}
    for origin in graph:
        if origin in paths or origin[1] > limit:
            continue
        paths[origin] = {}
        stack = [origin]
        while stack:
            u = stack.pop()
            for v, wire, sign in graph[u]:
                if v[1] > limit:
                    continue
                via = step(paths[u], wire, sign)
                if v not in paths:
                    paths[v] = via
                    stack.append(v)
                elif sign > 0:
                    row, _ = reduce_row(basis, combine(via, 1, paths[v], -1))
                    if row:
                        k = max(row)
                        common = gcd(*row.values()) * (1 if row[k] > 0 else -1)
                        basis[k] = {j: x // common for j, x in row.items()}
    return basis


def trace(graph, origin, forward):
    paths = {origin: {}}
    queue = deque([origin])
    while queue:
        u = queue.popleft()
        for v, wire, sign in graph[u]:
            if v not in paths and (not forward or sign > 0):
                paths[v] = step(paths[u], wire, sign)
                queue.append(v)
    return paths


def ratios(graph, start, end, basis, forward):
    """A date is usable only if the path reduces to a multiple of the anchor."""
    paths = trace(graph, start, forward)
    if end not in paths:
        return None
    scale, d = reduce_row(basis, paths[end])
    assert scale, "two distinct anchors required"
    pivot = max(scale)

    def date(u, wire=None):
        if u not in paths:
            return None
        path = paths[u] if wire is None else step(paths[u], wire, 1)
        w, h = reduce_row(basis, path)
        a = w.get(pivot, 0)
        if combine(w, scale[pivot], scale, -a):
            return None
        return Fraction(a * d, scale[pivot] * h)

    return date


def reading(dates):
    """Index the witnessed positions. Never compress gaps in a supplier's book."""
    fixed = [t for t in dates if t is not None]
    assert all(t < u for t, u in zip(fixed, fixed[1:]))
    indices = [-1] + [i for i, t in enumerate(dates) if t is not None] + [len(dates)]

    def at(t):
        k = bisect_left(fixed, t)
        if k < len(fixed) and fixed[k] == t:
            return indices[k + 1], True
        if indices[k] + 1 == indices[k + 1]:
            return indices[k + 1], False
        return None

    return at


def prepare(first, second):
    left, a, signals = first
    right, b, anchors = second
    assert a.keys().isdisjoint(b) and len(anchors) == 2
    g, _, p = links(a, left, False)
    f, streams, q = links(b, right, True)
    assert len(streams) == 2
    l_basis, r_basis = calibrate(g), calibrate(f)

    def predict(forward=False, control=False):
        ld = ratios(g, p[signals[0]], p[signals[1]], {} if control else l_basis, forward)
        rd = ratios(f, q[anchors[0]], q[anchors[1]], {} if control else r_basis, forward)
        if ld is None or rd is None:
            return None
        offers = [
            reading([rd(u, (src, right)) for u in streams[src]])
            for src in sorted(streams)
        ]
        rows = []
        for credit in signals[2:]:
            t = ld(p[credit])
            if t is None:
                rows.append(None)
            else:
                assert t > 1
                rows.append([get(t) for get in offers])
        return rows

    return predict
