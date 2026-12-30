"""Signed passages between tickets. Each reader needs only its own group's books."""

from collections import Counter, defaultdict
from itertools import groupby
from math import gcd


def blocks(row):
    """Whole intakes and the next immediate issues, numbered on each lane."""
    near, order, word = row
    incoming = outgoing = ()
    counts = Counter()
    for receive, seq in groupby(word, key=lambda x: x >= 3):
        part = []
        for x in seq:
            counts[x] += 1
            v = order[x-3] if receive else near[x]
            part.append((v, counts[x]))
        if receive:
            incoming = tuple(part)
        else:
            outgoing = tuple(part[:3])
            if incoming:
                yield incoming, outgoing
            incoming = ()


def add(a, b, factor):
    for k, v in b.items():
        t = a.get(k, 0) + factor*v
        if t:
            a[k] = t
        else:
            a.pop(k, None)


class Circuits:
    """Exact row span of closed walks. No tolerance or fitted time."""

    def __init__(self, rows):
        self.basis = {}
        for row in sorted(rows, key=len):
            y = self.reduce(row.copy())
            if y:
                k = min(y)
                scale = gcd(*y.values()) * (1 if y[k] > 0 else -1)
                self.basis[k] = {u: n//scale for u, n in y.items()}

    def reduce(self, row):
        while row:
            k = min(row)
            if k not in self.basis:
                break
            pivot = self.basis[k]
            value = row[k]
            if pivot[k] != 1:
                for u in row:
                    row[u] *= pivot[k]
            add(row, pivot, -value)
        return row


def passages(panel, source):
    graph = defaultdict(list)
    for u, book in panel.items():
        for incoming, outgoing in blocks(book):
            form = (u, tuple(v for v, _ in incoming), tuple(v for v, _ in outgoing))
            for i, (v, n) in enumerate(incoming):
                if v not in panel and v != source:
                    continue
                for j, (w, m) in enumerate(outgoing):
                    if w not in panel and w != source:
                        continue
                    a, b = (v, u, n), (u, w, m)
                    key = form, i, j
                    graph[a].append((b, key, 1))
                    graph[b].append((a, key, -1))
    return graph


def paths(graph):
    tree, component, cycles = {}, {}, []
    for root in graph:
        if root in tree:
            continue
        tree[root] = {}
        component[root] = root
        queue = [root]
        for u in queue:
            for v, key, sign in graph[u]:
                if v in tree and sign < 0:
                    continue
                path = tree[u].copy()
                add(path, {key: sign}, 1)
                if v in tree:
                    assert component[v] == root
                    add(path, tree[v], -1)
                    if path:
                        assert sum(path.values()) == 0
                        cycles.append(path)
                else:
                    tree[v] = path
                    component[v] = root
                    queue.append(v)
    return tree, component, Circuits(cycles)


def compare(panel, source, receiver, marks):
    """Return each interval's signed length and whether its ratio is forced."""
    assert source not in panel and receiver in panel
    tree, groups, circuits = paths(passages(panel, source))
    tickets = [(source, receiver, n) for n in marks]

    def difference(a, b):
        if a not in tree or groups[a] != groups.get(b):
            return None
        row = tree[b].copy()
        add(row, tree[a], -1)
        return row

    ref = difference(tickets[0], tickets[1])
    if ref is None:
        return None
    scale = sum(ref.values())
    assert scale > 0
    intervals = {}
    for i, a in enumerate(tickets):
        for j in range(i+1, len(tickets)):
            row = difference(a, tickets[j])
            if row is None:
                continue
            n = sum(row.values())
            assert n > 0
            test = {k: scale*v for k, v in row.items()}
            add(test, ref, -n)
            intervals[i, j] = n, not circuits.reduce(test)
    return intervals
