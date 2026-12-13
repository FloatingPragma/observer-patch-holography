"""No centre, purse, price cap or evolving route record. Retain the electric links."""

from collections import defaultdict
from itertools import combinations, pairwise
import networkx as nx

from ....reciprocal_seam.electric import repair_terms
from ..tie_sphere.study import chart

FIXED = (12, 19, 45)
OFFSET = 128
A = (1 - 1j) / 2
B = (1 + 1j) / 2


def apparatus(mounted=False):
    g, order = chart(mounted)
    edges = [(a, b) for _, a, b in order]
    slots = {
        edge: (k, s)
        for k, (a, b) in enumerate(edges)
        for edge, s in [((a, b), 1), ((b, a), -1)]
    }
    # A held third at each leaf. Fresh balanced links end at the double.
    f = [OFFSET] * len(edges)
    arms = []
    for i in FIXED:
        path = min(nx.all_shortest_paths(g, i, 0))
        arms.append(path)
        for e in pairwise(path):
            k, s = slots[e]
            f[k] += s
    first = next(e for e in edges if 0 in e)
    assert first == (0, 4)
    g.remove_nodes_from(FIXED)
    assert nx.is_connected(g) and g.size() == 102
    pairs = []
    for m in g:
        for x, y in combinations(sorted(g[m]), 2):
            p, q = slots[x, m][0], slots[m, y][0]
            pairs.append((max(p, q), min(p, q), m, x, y))
    pairs.sort()
    return g, slots, bytes(f), arms, [p[2:] for p in pairs]


def launch(data, peer=4, sign=-1):
    _, slots, f, _, _ = data
    k, s = slots[0, peer]
    assert s == 1
    v = defaultdict(complex)
    for term in repair_terms(6, 0, int(f[k]) - OFFSET):
        g = f[:k] + bytes([OFFSET + term.flux]) + f[k + 1 :]
        # Coin is a common normalized factor, independent of label order.
        coeff = float(term.amplitude) * (1 if term.left == 4 else -sign)
        v[(0, peer, g) if term.left == 4 else (peer, 0, g)] += coeff / (2**0.5)
    return dict(v)


def shift(f, slots, path):
    y = bytearray(f)
    for e in pairwise(path):
        k, s = slots[e]
        y[k] += 3 * s
    return bytes(y)


def partner(word, slots):
    u, c, f = word
    return c, u, shift(f, slots, (c, u))


def destination(word, slots, m, x, y):
    """Restricted to one occupied edge. Vacancy–single swap across the pivot."""
    u, c, f = word
    if u == m and c in (x, y):
        peer = x + y - c
        return u, peer, shift(f, slots, (c, m, peer))
    if c == m and u in (x, y):
        return x + y - u, c, f
    return word


def service_index(order):
    eligible = defaultdict(list)
    for j, (m, x, y) in enumerate(order):
        for k in (x, y):
            eligible[m, k].append(j)
            eligible[k, m].append(j)
    return eligible


def tied(w, z, slots, m, x, y):
    i, j = slots[x, m][0], slots[m, y][0]

    def price(flux):
        return (flux[i] - OFFSET) ** 2 + (flux[j] - OFFSET) ** 2

    return price(w[2]) == price(z[2])


def sweep(data, v, reverse=False, whole=False, equal=False):
    g, slots, _, _, order = data
    if reverse:
        order = order[::-1]
    enabled = service_index(order)
    agenda = [defaultdict(complex) for _ in range(len(order) + 1)]

    def enqueue(w, a, after):
        j = next((k for k in enabled[w[:2]] if k > after), len(order))
        agenda[j][w] += a

    for w, a in v.items():
        enqueue(w, a, -1)
    for j, (m, x, y) in enumerate(order):
        for w, a in agenda[j].items():
            if not a:
                continue
            z = destination(w, slots, m, x, y)
            assert z != w
            if equal and not tied(w, z, slots, m, x, y):
                enqueue(w, a, j)
                continue
            if not whole:
                enqueue(w, a * (B if reverse else A), j)
            enqueue(z, a if whole else a * (A if reverse else B), j)
        agenda[j].clear()
    return {w: a for w, a in agenda[-1].items() if a}
