"""Identify the delay space and read closed intervals using only booked contacts."""

from collections import Counter, defaultdict, deque
from hashlib import sha256
from itertools import combinations, groupby, product
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
LISTENERS = (3, 11, 5)
ZONES = {3: {3, 6, 9, 12, 15, 21, 23},
         11: {11, 13, 14, 17, 18, 29, 31},
         5: {5, 7, 8, 16, 19, 25, 27}}
JOIN = {0}.union(*ZONES.values())


def records(held=False):
    if held:
        title = "held"
        digest = "ebf944400e0d36cb9758f51132e049dcaf2ce5889b09d69a2312158b48280cd5"
        settings = [(s, n, p) for s in range(31000, 31032)
                    for n in (2, 3, 4, 6) for p in (False, True)]
    else:
        title = "calibration"
        digest = "24a5363efa3249810a414b0b9a7802be6ae1956d6ef46a6ecb949c06869bf7ed"
        settings = [(10000 + i, 2 + i % 3, False) for i in range(160)]
    raw = gzip.decompress((HERE / (title + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    data = json.loads(raw)
    assert [tuple(case[:3]) for case in data] == settings
    for seed, n, rev, _, row in data:
        yield (seed, n, rev), {int(h): site for h, site in row.items()}


def groups(site):
    near, priority, words = site
    for issue, stream in groupby((w & 7 for w in bytes.fromhex(words)), lambda w: w < 3):
        slots = list(stream)
        if issue:
            yield True, tuple(near[w] for w in slots)
        else:
            assert slots == sorted(set(slots)) and max(slots) < 6
            yield False, tuple(priority[w - 3] for w in slots)


def broadcasts(source):
    serial = Counter()
    seen = False
    for issue, peers in groups(source):
        if not issue:
            seen = True
            continue
        offers = {}
        for k, v in enumerate(peers):
            serial[v] += 1
            if seen and k < 3:
                offers[v] = serial[v]
        if len(offers) > 1:
            yield offers


def graph(sites):
    """Match the original tickets. A vertex is an intake, never a service index."""
    sent, received = defaultdict(list), defaultdict(list)
    nodes = {}
    for h, site in sites.items():
        ordinal = credit = 0
        for issue, peers in groups(site):
            if issue:
                for k, v in enumerate(peers):
                    sent[h, v].append((h, ordinal) if ordinal and k < 3 else None)
            else:
                ordinal += 1
                credit += len(peers)
                nodes[h, ordinal] = (credit, peers)
                for v in peers:
                    received[v, h].append((h, ordinal))
    adj = {u: [] for u in nodes}
    for wire in sorted(sent.keys() | received.keys()):
        if not set(wire) <= sites.keys():
            continue
        assert len(sent[wire]) == len(received[wire])
        for x, y in zip(sent[wire], received[wire]):
            if x is None:
                continue
            edge = wire + (len(nodes[x][1]), len(nodes[y][1]))
            adj[x].append((y, edge, 1))
            adj[y].append((x, edge, -1))
    return adj, nodes, received


def label(adj):
    """Path length with signs. A disconnected component gets its own origin."""
    height = {}
    for start in adj:
        if start in height:
            continue
        height[start] = start, 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v, _, sign in adj[u]:
                proposed = start, height[u][1] + sign
                if v not in height:
                    height[v] = proposed
                    queue.append(v)
                else:
                    assert height[v] == proposed
    return height


def constraints(adj):
    """All fundamental circuit equations as signed counts of delay types."""
    paths = {}
    for start in adj:
        if start in paths:
            continue
        paths[start] = Counter()
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v, edge, sign in adj[u]:
                if v not in paths:
                    paths[v] = paths[u].copy()
                    paths[v][edge] += sign
                    queue.append(v)
                elif sign == 1:
                    row = paths[u].copy()
                    row[edge] += 1
                    row.subtract(paths[v])
                    if any(row.values()):
                        assert row.total() == 0
                        yield row


def add_row(basis, bits):
    while bits:
        pivot = bits.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = bits
            return
        bits ^= basis[pivot]


def variables(sites):
    wires = [(h, v) for h, site in sorted(sites.items()) for v in site[0] if v in sites]
    assert len(wires) == 2 * (len(sites) - 1)
    assert all((v, h) in wires for h, v in wires)
    reach = {min(sites)}
    for _ in sites:
        reach.update(v for h, v in wires if h in reach)
    assert reach == sites.keys()
    return {(h, v, s, t): i for i, ((h, v), s, t) in
            enumerate(product(wires, (1, 2, 3), (1, 2, 3)))}


def subset(sites, homes):
    return {h: sites[h] for h in sorted(homes)}


def calibration():
    assert len(JOIN) == 22 and 0 not in set.union(*ZONES.values())
    panels = list(ZONES.values()) + [JOIN]
    bases = [{} for _ in panels]
    columns = []
    first = [None] * len(panels)
    for k, (_, sites) in enumerate(records(), 1):
        for i, homes in enumerate(panels):
            private = subset(sites, homes)
            index = variables(private)
            if k == 1:
                columns.append(index)
            assert columns[i] == index
            adj, _, _ = graph(private)
            label(adj)
            if first[i] is not None:
                continue
            for row in constraints(adj):
                bits = sum(1 << index[key] for key, n in row.items() if n % 2)
                add_row(bases[i], bits)
            if len(bases[i]) == len(index) - 3 * len(homes):
                first[i] = k
    return [(len(c), len(b), f) for c, b, f in zip(columns, bases, first)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(calibration())
