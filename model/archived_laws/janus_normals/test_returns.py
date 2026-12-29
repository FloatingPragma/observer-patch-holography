from itertools import product
from math import hypot, isclose, sqrt

import numpy as np
import pytest

from . import counts, law, paired, return_net, returns, trial
from ..janus import network


def test_disjoint_contacts():
    for level, homes, pairs in [(0, 20, 7), (1, 80, 24)]:
        near = network.levels()[level][0].across.tolist()
        panel = list(returns.panel(level))
        assert len(near) == homes and len(panel) == pairs
        assert len({i for two in panel for i in two}) == 2*pairs
        assert all(near[i][0] == h and near[h][2] == i for i,h in panel)
    assert near[0] == [4, 3, 8] and (8, 0) in panel


@pytest.mark.parametrize("level", [0, 1])
def test_incoming_dependencies_and_masks(level):
    seed = 49800000+level*10000
    runs = [return_net.settle(level, seed, 1, i) for i in range(3)]
    assert len({network.digest(pages, logs) for pages, logs, _ in runs}) == 1
    assert len({tuple(sequence) for _, _, sequence in runs}) == 3
    for _, books, trace in runs:
        n = len(books)
        assert len(trace) <= n*(n+4)
        second = {}
        for src, h in returns.panel(level):
            first = trace.index(h)
            second[h] = trace.index(h, first+1)
            assert trace.index(src) < second[h]
            assert books[h][0][h][1][2] == books[src][0][src][0][:1]
            assert books[src][0][src][1][0] == books[h][0][h][0]
    # Remove the intermediate answer from the final score, retaining only the two inputs.
    _, _, book = returns.independent((level, seed, 1))
    totals = []
    items = []
    for src, h in returns.panel(level):
        triple = book[h][0], book[src][0], book[h][2]
        items.append([*returns.classify(triple), 1])
        p, v, t = (w*law.V[q] for q, w, _, _ in triple)
        if abs(p@v) > .9:
            continue
        totals.append((np.sign(p@v)*(p@t), (v-(p@v)*p)@t/law.S, np.cross(v,p)@t/law.S))
    np.testing.assert_allclose(returns.measure(items)[2], np.mean(totals, axis=0), atol=1e-14)


@pytest.mark.parametrize("h", trial.HANDS)
def test_composition_by_integrating_all_intermediate_answers(h):
    # Evaluate each conditional row separately before integrating out the first reply.
    for p in law.V:
        states = law.V
        references = (states@p)[:,None]*p
        response = (references+states)/2+h*paired.C*np.cross(states,p)
        transition = (1+response@states.T)/12
        assert transition.min() >= -1e-14
        np.testing.assert_allclose(transition.sum(axis=1), 1, atol=1e-14)
        transverse = states-references
        expected = (references+(.25-(h*paired.C)**2)*transverse+h*paired.C*np.cross(states,p))/9
        np.testing.assert_allclose(transition@transition@states, expected, atol=1e-14)


def test_separating_count():
    target, limit, rival = counts.support()
    assert isclose(target, paired.S*(paired.C**2-.25+.8*paired.C)/9)
    assert isclose(limit, target/3)
    assert sorted(rival) == ["plain","same","same"]
    assert paired.S*hypot(1,.8)/81 < limit
    for n in range(5):
        for word in product(("same","opposite","fair","plain"), repeat=n):
            if word != ("same","same"):
                assert counts.value(word) <= limit + 1e-14


def test_precommitted_projections():
    data = returns.records()
    for entry, (level, h) in zip(data, product((0,1),trial.HANDS), strict=True):
        assert (entry["level"], entry["hand"]) == (level, h)
        assert entry["first"] == 49800000+10000*level+2500*trial.HANDS.index(h)
        assert entry["count"] == 1024*(level+1)
        z = complex(.5,h*paired.C)
        for k, rows in zip((1,2),entry["rows"],strict=True):
            assert sum(row[-1] for row in rows) == entry["count"]*len(list(returns.panel(level)))
            n, d, scores = returns.measure(rows)
            expected = (1/sqrt(5),paired.S*(z**k).real,paired.S*(z**k).imag)
            assert n and max(abs(x-y/3**k) for x,y in zip(scores, expected, strict=True)) < d
        _, d, (_, x, y) = returns.measure(entry["rows"][1])
        assert (x+d < 0) == bool(h and level)
        assert (abs(x-paired.S/18) > d) == bool(h or level)
        assert (abs(y) > d) == bool(h)
        if level:
            forecast = returns.forecast(data[trial.HANDS.index(h)])
            for value, (low, high) in zip((x,y),forecast,strict=True):
                assert low <= value <= high
        if h:
            fraction = counts.bound(entry)[2]
            expected = (.396 if h > 0 else .561) if level else 0
            assert expected <= fraction < expected+.001
