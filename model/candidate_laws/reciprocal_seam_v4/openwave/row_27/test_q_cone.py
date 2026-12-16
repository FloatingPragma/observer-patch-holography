"""Check replies independently from incidence, then audit all distance paths."""

import json
from collections import deque
from fractions import Fraction as F
from math import log, pi

import pytest

from . import q_cone as qc


def test_pair_data_from_incidence_and_reversed_input():
    r = qc.report()
    saved = json.loads(qc.OUT.read_bytes())
    for k, x in r.items():
        if type(x) is float:
            assert saved[k] == pytest.approx(x, abs=1e-12, rel=0)
        else:
            assert saved[k] == json.loads(json.dumps(x, default=str))
    edges = r["links"]
    p, h, panel, idx = qc.qr.q.apparatus()
    g = p.chart
    # A different branch and a translated compensator.
    other = qc.qr.q.sharp(h, panel, idx[-1], True)
    assert qc.measure(g, edges, other) == r["signed_mean_differences"]

    def sides(e):
        return [(g.index[e], 1), (g.index[e[::-1]], -1)]

    for i, x in enumerate(edges):
        for j, y in enumerate(edges):
            coefficient = sum(
                F(2 * a * b, g.area[k])
                for k, a in sides(x)
                for l, b in sides(y)
                if k == l
            )
            assert r["signed_mean_differences"][i][j] == coefficient
    assert len(edges) == 40


def test_disjoint_routing_and_guard():
    r = json.loads(qc.OUT.read_bytes())
    edges = r["links"]
    pairs = [
        [
            j
            for j, b in enumerate(edges)
            if set(a).isdisjoint(b) and F(r["signed_mean_differences"][i][j])
        ]
        for i, a in enumerate(edges)
    ]
    assert sum(map(len, pairs)) == 222
    walk = []
    for i in range(len(edges)):
        lengths = {i: 0}
        q = deque([i])
        while q:
            u = q.popleft()
            for v in pairs[u]:
                if v not in lengths:
                    lengths[v] = lengths[u] + 1
                    q.append(v)
        assert len(lengths) == 40
        walk.append(lengths)
    assert max(max(d.values()) for d in walk) == r["max_steps"] == 4
    mass = qc.qr.survey()[-1]
    cost = 0
    losses = [0, 0]
    for gain, vals in r["mass_from_0_1"].items():
        assert sum(map(int, vals)) == mass[int(gain)]
        for i, v in enumerate(vals):
            count = max(walk[u][w] for u in r["rims"][gain] for w in r["rims"][str(i)])
            assert count == r["max_steps_by_gain_to_0_1"][gain][i]
            losses[i] += int(v)
            cost += count * int(v)
    assert losses == [32, 34]
    assert cost == 204 and 2 * pi * cost / 8748 < 0.147 < log(2)
    # Without reciprocal controls a one-way mean does not bound a range.
    directed = [[int(i < j) for j in range(40)] for i in range(40)]
    assert qc.paths(edges, directed)[0][1] == 40
    for k in range(40):
        for i in pairs[k]:
            assert abs(F(r["signed_mean_differences"][k][i])) >= F(2, 5)
