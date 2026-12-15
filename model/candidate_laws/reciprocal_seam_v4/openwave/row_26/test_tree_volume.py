"""Archive checks and an independent first-sweep propagation without moment closure."""

from collections import defaultdict
import json
import math

import networkx as nx
import numpy as np
import pytest

from . import tree_volume as t, tree_orders as o, member_correlation as mc


def test_priority_table():
    g, slots, keys = o.unpack()
    assert len(g) == 139530 and int((slots >= 0).sum()) == 134809 and len(keys) == 15461
    assert t.summary() == json.loads(t.OUT.read_bytes())
    assert set(map(len, (word for _, word, _ in keys))) == set(range(6, 17, 2))
    for edges, word, order in keys:
        n = len(word) // 2
        assert sorted(i for e in edges[:n] for i in e) == list(range(2 * n))
        assert len(edges) == 2 * n - 1 and sorted(order) == list(range(2 * n - 1))
        assert nx.is_tree(nx.Graph(edges))
    for x in json.loads(mc.OUT.read_bytes())["inputs"]["examples"]:
        r = np.flatnonzero(g["id"] == x["group"]).item()
        edges, word, order = keys[slots[r]]
        assert edges == x["strict"] + x["quiet"] and word == x["letters"]
        assert {
            frozenset(tuple(edges[order[j]]) for j in layer)
            for layer in o._layers([edges[k] for k in order])
        } == {
            frozenset(mc.guide(x, 0).edges[j] for j in layer)
            for layer in mc.guide(x, 0).layers
        }
    with pytest.raises(ValueError, match="open boundary"):
        t.find(4076937698)


def classical(key, f):
    edges, letters, order = key
    init = tuple(int(c in "AC") for c in letters)
    dist = {init: 1.0}
    n = len(init) // 2
    for step in order:
        i, j = edges[step]
        e = f
        if step < n:
            if "B" in (letters[i], letters[j]):
                e += 3
            if letters[i] not in "AB":
                e = -e
        elif init[i] < init[j]:
            e = -e
        dest = defaultdict(float)
        for q, p in dist.items():
            b = list(q)
            b[i], b[j] = b[j], b[i]
            delta = 3 * (q[i] - q[j])
            g = math.pi / 4
            w = math.hypot(g, (2 * delta * e + delta**2) / 216)
            r = (g * math.sin(w) / w) ** 2 if delta else 0.0
            dest[q] += p * (1 - r)
            if r:
                dest[tuple(b)] += p * r
        dist = dest
    return np.array(list(dist)), np.array(list(dist.values()))


def test_large_tree_second_moments():
    _, _, keys = o.unpack()
    selected = [next(k for k in keys if len(k[1]) == 2 * n) for n in range(3, 9)]
    for key in selected:
        for f in t.FIELDS:
            strict, lower, u, edges, flux = t.panel([key], f)
            mu, c, _ = t.moments(lower, u, edges, flux)
            events, prob = classical(key, f)
            assert np.max(abs(c[0] - events.T @ (prob[:, None] * events))) < 2e-13
            assert np.max(abs(mu[0] - prob @ events)) < 2e-13
            d = t.meters(strict, mu, c)
            assert np.linalg.eigvalsh(d["gram"][0]).min() >= 2 * 0.49 ** strict.shape[1]
            assert d["volume"][0] <= d["limit"][0] + 1e-12


def test_full_amplitudes_and_vacancy_prices():
    from . import member_price as p

    for x in json.loads(mc.OUT.read_bytes())["inputs"]["examples"]:
        key, _ = t.find(x["group"])
        for f in t.FIELDS:
            s = mc.guide(x, f)
            probs = abs(s.evolve(len(s.layers))) ** 2
            lower = (np.array(s.words) == 5).astype(int)
            a, b = np.array(x["strict"]).T
            diff = lower[:, a] - lower[:, b]
            gr = diff.T @ (probs[:, None] * diff)
            d = t.run([key], f)
            assert np.max(abs(d["gram"][0] - gr)) < 2e-13
            labels, w = p.weights(s)
            vec = sum(w.values()).sum(axis=1)
            assert np.max(abs(vec - d["extra"][0, np.argsort(d["upper"][0])])) < 2e-13
            assert sorted(d["upper"][0]) == list(labels)
