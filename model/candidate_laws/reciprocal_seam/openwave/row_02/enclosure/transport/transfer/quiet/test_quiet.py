"""Reconstruct the measurements without the static work formula."""

from itertools import combinations
import json
import cmath

import networkx as nx
import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.quiet import (
    measure as m,
)

DATA = json.loads(m.OUT.read_bytes())


def test_replay():
    assert DATA == m.run(full=True)
    assert DATA["at_664_toward_688"] == {
        "unprepared": ["3", "19/9"],
        "one_wait_after": "1",
        "one_wait_inside": "1/3",
    }
    assert sum(DATA["destinations"]["prepared"]["checked"]) == 395342748502


def test_unfiltered_small_positions():
    # Deliberately create modular collisions and check that the filter
    # retains every valid assignment, including a donor destination.
    owners = [664, 1, 2, 3, 4, 5, 6, 7, 8]
    q = dict(zip(owners, [-3, 1, 1, 1, 0, 0, 0, 0, -3], strict=True))
    h = np.array([[i % 3, 0] for i in range(len(owners))])
    report = m.locations.classify(owners, q, h)
    expected = []
    for b in range(1, 8):
        for new in combinations(set(owners) - {8, b}, 3):
            final = {v: (-3 if v in (8, b) else int(v in new)) for v in owners}
            if not (np.array([final[v] - q[v] for v in owners]) @ h).any():
                donors = sorted({1, 2, 3} - set(new))
                targets = sorted(set(new) - {1, 2, 3})
                expected.append((b, donors, targets))
    assert sorted((b, u, sorted(v)) for b, u, v in report["retained"]) == sorted(
        expected
    )


def test_fields_and_phase():
    links, owners, d, face, stars = m.cut.chart()
    # Construct a balanced reference on a tree, directing the missing
    # exterior balance to one boundary owner. Add a time-varying background.
    boundary = min(set(owners) - stars)
    tree = list(nx.bfs_edges(nx.Graph(links), boundary))
    assert len(tree) == len(owners) - 1
    initial = m.sharp(DATA["owners"])
    electric = sp.Matrix([i % 5 - 2 for i in range(face.cols)])
    magnetic = sp.Matrix([i % 3 - 1 for i in range(face.cols)])
    for k, (label, t) in enumerate(DATA["tests"].items()):
        stock = initial.copy()

        def transfer(program):
            e = sp.zeros(len(links), 1)
            for a, b in program:
                e[links.index((a, b))] += m.Q[stock[b]] - m.Q[stock[a]]
                stock[a], stock[b] = stock[b], stock[a]
            return e

        transfer(t["stage"])
        q = {v: m.Q[stock[v]] for v in owners}
        target = sp.Matrix([q[i] for i in owners])
        target[owners.index(boundary)] -= sum(target)
        e = sp.zeros(len(links), 1)
        for a, b in reversed(tree):
            e[links.index(tuple(sorted((a, b))))] = q[b] * (1 if b < a else -1)
            q[a] += q[b]
        assert d * e == target
        e += face * electric
        g = transfer(DATA["moves"])
        assert stock[691] == 5 and stock[664] == 4

        # Each magnetic kick and drift is identical in the two histories.
        def amount(x):
            return x.dot(x) - magnetic.dot(face.T * x) / 3

        delta = (amount(e + g) - amount(e)) / 36
        assert str(delta) == t["work"]
        assert not any(face.T * g)
        assert transfer(DATA["moves"][::-1]) == -g
        for n, r in DATA["coherent_control"].items():
            x, y = r["pairs"][k]
            z = complex(2 * x - 1, 2 * y - 1)
            assert abs(z - cmath.exp(-1j * int(n) * float(delta) / 3)) < 2e-12
            assert r["marked"] == [0.5, 0.5]
            if label == "11":
                assert r["pairs"][k] == r["predict_11"]


def test_two_stationary_prices():
    assert [t["work"] for t in DATA["tests"].values()] == [
        "0",
        "-1/18",
        "-1/18",
        "-1/9",
    ]
    # Removing the real partial pulses would incorrectly predict no timing effect.
    assert len(DATA["moves"]) == 16
    assert DATA["moves"][1] == [664, 688]
