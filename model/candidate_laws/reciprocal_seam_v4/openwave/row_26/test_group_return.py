"""Direct evolution, separate cut enumeration, and index controls."""

from itertools import permutations, combinations
import json
import networkx as nx
import numpy as np
import pytest
from . import group_return as g
from ...dynamics import Sector
from ...runner import check


def test_lookup():
    receipt = json.loads(g.OUT.read_bytes())
    data = g.ci.g.clock.checked(g.DATA, receipt["patterns_sha256"])
    check(g.results(data), receipt)
    d = g.lookup(data, group=4085446856)
    assert (d["topology"], d["pattern"], d["unlike_bridges_min_max"]) == (
        2,
        292,
        [0, 0],
    )
    assert g.lookup(data, home=d["anchor"]) == d
    assert sum(receipt["closed_tree_by_unlike"].values()) == 134809
    assert (
        sum(receipt["counts"][key] for key in ("closed_tree", "cut", "open_tree"))
        == 139530
    )
    assert d["measured_gravitational_mass"] is d["measured_rest_energy"] is None
    with pytest.raises(ValueError):
        g.lookup(data, group=0)


def test_one_sweep_not_two():
    # Three strict pairs, two quiet contacts. Earlier and later placements
    # of the same quiet contacts should agree only on this one-sweep detector.
    strict = [(0, 1), (2, 3), (4, 5)]
    end = [(1, 2), (3, 4)]
    second = []
    for f in g.FIELDS:
        for j in range(8):
            labels = {a: 5 - (j >> (a // 2) & 1) for a, b in strict}
            labels.update({b: 9 - labels[a] for a, b in strict})
            quiet = [(b, a) if labels[a] < labels[b] else (a, b) for a, b in end]
            flux = [f + 3 * (labels[a] == 4) for a, b in strict] + [f, f]
            n = 3 + sum(labels[a] != labels[b] for a, b in quiet)
            for order in [(0, 1, 2, 3, 4), (0, 3, 1, 4, 2), (4, 3, 2, 1, 0)]:
                sec = Sector(
                    [(strict + quiet)[i] for i in order],
                    labels,
                    [flux[i] for i in order],
                )
                v = sec.evolve(len(sec.layers))
                yes = [
                    all(w[a] == 5 for a in labels if labels[a] == 5) for w in sec.words
                ]
                assert sum(yes) == 1
                np.testing.assert_allclose(
                    sum(abs(v[yes]) ** 2),
                    g.bound(n, f)["probability"],
                    atol=2e-14,
                    rtol=0,
                )
                if j == 0 and f == 0:
                    second.append(abs(sec.evolve(2 * len(sec.layers))[0]) ** 2)
    assert np.ptp(second) > 1e-4


def test_ring_cuts():
    t = {
        "strict": [[0, 1], [2, 3], [4, 5], [6, 7]],
        "quiet": [[1, 2], [3, 4], [5, 6], [7, 0], [1, 6]],
        "repairs": 4,
        "homes": 8,
    }
    got = list(g.trees(t))
    assert len(got) > 1
    assert got == [
        c
        for c in combinations(t["quiet"], 3)
        if nx.is_tree(nx.Graph([*t["strict"], *c]))
    ]
    for order in permutations(t["quiet"][:3]):
        trial = dict(t, quiet=[*order, *t["quiet"][3:]])
        assert len(list(g.trees(trial))) == len(got)
