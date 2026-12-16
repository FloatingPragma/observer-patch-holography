"""Check the leaf inference without sending the decoder any interior outcomes."""

from itertools import permutations

import networkx as nx
import numpy as np
import pytest

from ... import dynamics as law
from . import decode, leaves


@pytest.mark.parametrize("level,n,pairs", [(1, 21, 72), (2, 19, 42), (3, 21, 72), (4, 17, 30)])
def test_withheld_lower(level, n, pairs):
    result = leaves.check(level)
    assert (result["owners"], result["held"], result["diameter"]) == (n, pairs, 8)
    assert result["smallest"] > 2*leaves.RADIUS
    assert result["max_error"] < leaves.RADIUS


def test_all_priority_orders_on_two_forks():
    edges = [(0, 1), (0, 2), (0, 3), (3, 4), (3, 5)]
    for order in permutations(edges):
        first = {}
        for a, b in permutations((1, 2, 4, 5), 2):
            path = nx.shortest_path(nx.Graph(edges), a, b)
            priority = [order.index(tuple(sorted(p))) for p in zip(path, path[1:])]
            first[a, b] = 1+sum(np.diff(priority) < 0)
        tree, _ = decode.reconstruct(first)
        assert len(tree) == 6
        counts = decode.waits(first)
        for (a, b), (distance, keep) in counts.items():
            assert distance == first[a, b]+first[b, a]-1
            assert keep+counts[b, a][1] == distance-1


def test_full_receipts_and_a_changed_field():
    edges = leaves.guide(1)
    rates = leaves.scans(edges, 5)
    blank = leaves.scans(edges, 5, field=False)
    first = {p: int(np.argmax(record > leaves.RADIUS))+1 for p, record in rates.items()}
    active = decode.predict(first, leaves.calibration(5))
    held = decode.predict(first, .5)
    assert max(abs(held[p]-active[p]) for p in held) > 4*leaves.RADIUS
    for p, ordinal in first.items():
        assert abs(blank[p][ordinal-1]-held[p]) < 2e-11
    # Retain the full v5 comparison tape on the most discriminating launch.
    a, b = max(first, key=lambda p: abs(held[p]-active[p]))
    sector, sample = leaves.launch(edges, a, 5)
    local = next(i for i, layer in enumerate(sector.layers) if any(b in edges[k] for k in layer))
    stop = local+1+(first[a, b]-1)*len(sector.layers)
    terminal = law.release(sample, edges, stop)
    assert {t for _, _, t in terminal} == {t for _, _, t in sample}
    outcomes = law.distribution(terminal)
    arrived = sum(x for (w, _), x in outcomes.items() if w[sector.owners.index(b)] == 5)
    assert abs(arrived-active[a, b]) < 2e-11
    for (word, field), value in outcomes.items():
        if value > 1e-14:
            position = sector.owners[word.index(5)]
            assert sum(x*x for x in field) == 9*nx.shortest_path_length(nx.Graph(edges), a, position)


def test_late_signal_breaks_the_tie():
    one, two = leaves.ambiguous()
    for pair, i in [((0, 4), 1), ((4, 0), 2)]:
        assert np.allclose(one[pair][:i+1], two[pair][:i+1], atol=2e-11, rtol=0)
        assert abs(one[pair][i+1]-two[pair][i+1]) > .03


def test_incomplete_or_incompatible_records():
    with pytest.raises(ValueError):
        decode.reconstruct({(0, 1): 1})
    with pytest.raises(ValueError):
        decode.reconstruct({(0, 1): 1, (1, 0): 0})
    with pytest.raises(ValueError):
        decode.reconstruct({p: 1 for p in permutations(range(3), 2)})
    with pytest.raises(ValueError):
        decode.waits({(i, j): 1+int((i-j) % 3 == 1) for i, j in permutations(range(3), 2)})
