"""Identify partners from unordered nine-word receipts. No name carries a location."""

from collections import Counter, defaultdict

import networkx as nx

from . import journal


def measured(words, bits):
    if not 0 <= bits <= journal.BITS:
        raise ValueError("Invalid precision")
    step = journal.UNIT >> bits
    return tuple((x + step // 2) // step for x in words)


def launch(pages, bits):
    unit = 1 << bits
    possible = [w for w in pages if all(abs(x) in (2 * unit, 3 * unit) for x in w)]
    if len(possible) != 1:
        raise ValueError("No unique opening page")
    return tuple(x // unit for x in possible[0])


def column(words, k):
    return tuple(words[3 * ((k + i) % 3) + k] for i in range(3))


def reversed_rows(v):
    return (v[1], v[0], v[2])


def retained(words):
    q = [abs(words[4 * i]) * journal.UNIT for i in range(3)]
    return tuple((-q[(i + 1) % 3], q[i - 1]) for i in range(3))


def initial(words, k, bits):
    q = [abs(words[4 * i]) for i in range(3)]
    sign = -1 if words[k] > 0 else 1
    outgoing = tuple(sign * q[(k + i) % 3] for i in range(3))
    memory = retained(words)
    y, _ = journal.send(words, tuple(x * journal.UNIT for x in words), memory)
    expected = measured(tuple(y[k][(k + i) % 3] for i in range(3)), bits)
    return column(words, k), reversed_rows(outgoing), reversed_rows(expected)


def candidates(pages, bits):
    """One omission per home. Its first two receptions are retained."""
    first = [launch(p, bits) for p in pages]
    pools = defaultdict(set)
    keys = {}
    data = {}
    for h, entry in enumerate(first):
        for k in range(3):
            a, b, c = initial(entry, k, bits)
            pools[a, b].add((h, k))
            keys[h, k] = (a, b, c)
            data[h, k] = {
                column(w, k) for w in pages[h] if w != tuple(x << bits for x in entry)
            }
    domains = {}
    initial_count = Counter()
    for (h, k), (a, b, c) in keys.items():
        others = {p for p in pools[b, a] if p[0] != h}
        initial_count[len(others)] += 1
        domains[h, k] = {p for p in others if c in data[p] and keys[p][2] in data[h, k]}
    return domains, first, initial_count


def aligned(pages, p, k, first):
    g, t = p
    sign = 1 if first[k] < 0 else -1
    return [
        tuple(sign * w[3 * ((k + t + 1 - i) % 3) + t] for i in range(3))
        for w in pages[g]
    ]


def possible(data, a, lookup):
    # A true pair obeys X_i-X_j = Y_j-Y_i at every shared reading.
    # Allow the worst two terminal sends and one omission at each recipient.
    missed = 0
    for A, B, C in data:
        if not any(
            abs(B + y - v) <= 2 and abs(C + z - w) <= 2
            for x, y, z in a
            for v, w in lookup.get(A + x, ())
        ):
            missed += 1
            if missed > 4:
                return False
    return True


def prune(pages, first, edges):
    """Only delete an option ruled out in every compatible reading."""
    while True:
        size = sum(map(len, edges.values()))
        for (h, i), partners in edges.items():
            for j in range(3):
                if i == j or len(partners) < 2:
                    continue
                diffs = [
                    tuple(w[3 * r + i] - w[3 * r + j] for r in range(3))
                    for w in pages[h]
                ]
                # Union over all remaining partners and pages. Even allow
                # a different partner for j on every test of a proposed i.
                lookup = defaultdict(set)
                for q in edges[h, j]:
                    for a, b, c in aligned(pages, q, j, first[h]):
                        for x in range(a - 2, a + 3):
                            lookup[x].add((b, c))
                for p in sorted(partners):
                    if not possible(diffs, aligned(pages, p, i, first[h]), lookup):
                        partners.remove(p)
                        edges[p].remove((h, i))
        for p, row in edges.items():
            if len(row) == 1:
                q = next(iter(row))
                for rival in edges[q] - {p}:
                    edges[q].remove(rival)
                    edges[rival].remove(q)
        if not all(edges.values()):
            raise ValueError("No compatible partner")
        if sum(map(len, edges.values())) == size:
            break


def chart(edges):
    """Match the two corners of each shared side in opposite order."""
    graph = nx.Graph()
    corners = nx.Graph()
    for (h, i), (g, j) in edges.items():
        if edges[g, j] != (h, i):
            raise ValueError("Unpaired contact")
        graph.add_edge(h, g)
        for t in (0, 1):
            corners.add_edge((h, (i + t) % 3), (g, (j + 1 - t) % 3))
    if not nx.is_connected(graph) or any(d != 3 for _, d in graph.degree):
        raise ValueError("Invalid contact graph")
    return graph, list(nx.connected_components(corners))


def forecast(first, edges):
    """Replay only the wave from inferred launch words and contacts."""
    graph, classes = chart(edges)
    n = len(first)
    length = nx.eccentricity(graph)
    wave = [[tuple(x * journal.UNIT for x in v)] for v in first]
    memory = [retained(v) for v in first]
    for t in range(max(length.values())):
        outgoing = {}
        for h in range(n):
            if t <= length[h]:
                outgoing[h], memory[h] = journal.send(first[h], wave[h][t], memory[h])
        for h in range(n):
            if t < length[h]:
                lanes = [edges[h, k] for k in range(3)]
                wave[h].append(
                    tuple(
                        outgoing[g][j][(k + j + 1 - i) % 3]
                        for i in range(3)
                        for k, (g, j) in enumerate(lanes)
                    )
                )
    return classes, wave


def locate(pages, wave, bits):
    """Require unique order and exactly one missing page. No page indices supplied."""
    reference = [measured(w, bits) for w in wave]
    if len(set(reference)) != len(reference):
        raise ValueError("Indistinguishable pages")
    ix = {w: t for t, w in enumerate(reference)}
    if (
        len(pages) != len(wave) - 1
        or len(set(pages)) != len(pages)
        or not set(pages) <= ix.keys()
    ):
        raise ValueError("No single deletion")
    (absent,) = ix.keys() - set(pages)
    return [ix[w] for w in pages], ix[absent], wave[ix[absent]]
