"""Native one-tag sectors. Test earliest paired hits, including the waits."""

from itertools import permutations
import json

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import mark_relay as r


def operators(edges, root):
    nodes = sorted({v for pair in edges for v in pair})
    stock = dict.fromkeys(nodes, 1)
    stock[nodes[0]] = 3
    # Route the fixed exterior to one unused contact of A.
    tree = nx.Graph(edges)
    flux = {(a, b): 0 for a, b in edges}
    for source in nodes:
        path = nx.shortest_path(tree, source, root)
        for a, b in zip(path, path[1:]):
            if (a, b) in flux:
                flux[a, b] += 1
            else:
                flux[b, a] -= 1
    s = Sector(edges, stock, [flux[e] for e in edges])
    assert s.exterior == tuple(len(nodes) if i == root else 0 for i in nodes)
    assert len(s.words) == len(nodes)
    columns = {s.owners[w.index(3)]: i for i, w in enumerate(s.words)}
    assert np.all(s.electric == s.electric[0])
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    return columns, gates


def first(gates, i, j):
    a = np.eye(len(gates[0]), dtype=complex)[:, i]
    for t in range(len(a) * len(gates)):
        a = gates[t % len(gates)] @ a
        if abs(a[j]) > 1e-12:
            return t, abs(a[j]) ** 2
    raise AssertionError("No arrival")


def check(tree, order, names, cases):
    columns, ops = operators(order, names["A"])
    for a, b in cases:
        path = nx.shortest_path(tree, names[a], names[b])
        i, j = [columns[path[t]] for t in (0, -1)]
        # Supply 3 immediately before the first outward service at the source.
        start = next(t for t, g in enumerate(ops) if abs(g[columns[path[1]], i]) > 0.1)
        cycle = ops[start:] + ops[:start]
        hit, prob = first(cycle, i, j)
        # The far flag projects onto one basis word. Retain its probability.
        k = (hit + 1) % len(ops)
        home, back = first(cycle[k:] + cycle[:k], j, i)
        expected = r.receipt(tree, *[names[t] for t in (a, b)])
        assert hit + 1 + home == len(ops) * expected["periods"]
        assert abs(prob * back - expected["probability"]) < 1e-13


def test_all_priorities_and_added_branch():
    _, sites, _ = r.load()
    g = r.patch()
    for k in (0, 1):
        names = {s: v[k] for s, v in sites.items()}
        tree, _ = r.tree(g, names, "BCD")
        for order in permutations(tree.edges):
            check(tree, order, names, permutations("ABCD", 2))
        bigger, _ = r.tree(g, names, "BCDE")
        assert g.degree(names["A"]) > bigger.degree(names["A"])
        for order in (list(bigger.edges), list(bigger.edges)[::-1]):
            check(bigger, order, names, permutations("ABCDE", 2))


def test_optical_hold_and_converse():
    saved = json.loads(r.OUT.read_text())
    result = r.report()
    assert result["banks"] == saved["banks"]
    for k, b in enumerate(result["banks"]):
        q = b["core"]
        assert [q[s]["periods"] for s in ("AB", "AC", "AD", "BC", "BD", "CD")] == [
            2,
            4,
            4,
            2,
            2,
            2,
        ]
        assert q["AC"]["probability"] == q["AD"]["probability"] == 1 / 512
        assert b["extended"]["E"]["periods"] == [6, 4][k]
        assert all(len(v) == 3 for v in b["alternate"].values())
    f = result["optics"]
    assert f["held_D_at_4"] > 0.002 and f["phase_D_minus_C"] < -0.0019
    assert f["held_D_at_3"] < 1e-9 and f["held_E_at_4"] < 1e-9
    np.testing.assert_allclose(
        list(f["inferred_relative_squares"].values()), [1, 4, 3, 4], atol=1e-6, rtol=0
    )
    _, _, signals = r.load()
    alt = r.optics({s: 1.5 * x for s, x in signals.items()})
    assert abs(alt["gain"] - 1.5) < 1e-9 and alt["held_D_at_3"] < 1e-9
