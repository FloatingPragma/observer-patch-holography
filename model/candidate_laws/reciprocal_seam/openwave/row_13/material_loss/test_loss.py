"""Direct local distributions, exhaustive connected covers and a clock control."""

from collections import Counter
from itertools import combinations, product
import json

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.material_loss import (
    measure as m,
)


def test_receipt_and_all_local_questions():
    r = json.loads((m.HERE / "result.json").read_text())
    assert r == m.run()
    t, *_ = m.src.prior.loc.src.chart(1)
    g = nx.Graph(t.seams)
    squares = list(nx.find_cliques(nx.power(g, 2)))
    arms = m.src.colours.DET
    assert len(arms) == 48
    for row in r["matched"]:
        (a, b, x, y), pairs = m.LAYOUTS[row["layout"]]
        tips = sum(pairs, ())
        cols = set(tips)
        pos = row["charge"] // 3
        states = {}
        for bit, cross in product(range(2), repeat=2):
            z = np.zeros(80, int)
            low = [(a, x)[bit], (b, y)[pos]]
            z[list(cols)] = 1
            z[low] = 5
            z[[row["other_upper"][bit], row["destinations"][bit ^ cross]]] = 4
            assert Counter(z) == {0: 70, 1: 6, 4: 2, 5: 2}
            opts = [
                set(p)
                for p in combinations(np.flatnonzero(z), 3)
                if len(cols.intersection(p)) == 2 and nx.is_connected(g.subgraph(p))
            ]
            counts = sum(
                len(core) == 9 and len(set(low) & core) == 2 - pos
                for core in (p | q | s for p, q, s in combinations(opts, 3))
            )
            assert counts == 1 - cross
            states[bit, cross] = z

        # Same distribution on every maximal set of diameter two. The
        # signed colour vector factors out for any support, even across cuts.
        def reports(nodes, cross):
            return Counter(tuple(states[bit, cross][nodes]) for bit in (0, 1))

        assert all(reports(q, 0) == reports(q, 1) for q in squares)
        ends = row["comparison"][::3]
        assert nx.shortest_path_length(g, *ends) == 3
        assert not reports(ends, 0) & reports(ends, 1)
        # Charge-only sector information does not distinguish either case.
        for b in (0, 1):
            np.testing.assert_array_equal(
                np.take(m.src.prior.Q, states[b, 0]),
                np.take(m.src.prior.Q, states[b, 1]),
            )


def test_controlled_transposition():
    # Ancilla controls a swap and its inverse. Compare a relative price
    # with the common propagation removed on the two zero-charge words.
    v = np.array([1, 0, 0, 1], complex) / np.sqrt(2)
    swap = np.eye(4)[[0, 1, 3, 2]]
    r = m.clock()
    for x, name in [(0, "fixed"), (1 / 18, "injected"), (12 * np.pi, "alias")]:
        U = np.diag(np.exp(-1j * x * np.array([0, 1, 0, 1]) / 6))
        for n, expected in zip(r["waits"], r[name], strict=True):
            a, b = (swap @ np.linalg.matrix_power(U, n) @ v).reshape(2, 2)
            np.testing.assert_allclose(
                2 * np.vdot(a, b), complex(*expected), atol=1e-11
            )
    # A lower cannot be mistaken for an upper by this field control.
    assert m.src.prior.swap_term(5, 0).flux == 3


def test_actual_leaking_gate_and_charge_classes():
    chart, *_ = m.src.prior.loc.src.chart(1)
    g = nx.Graph(chart.seams)
    for layout in m.LAYOUTS.values():
        (a, b, x, y), pairs = layout
        tips = sum(pairs, ())
        (hole,) = set(g[x]) - set(tips) - {a, b}
        for other in (b, y):
            lows = [a, other]
            weak = [hole, a, b, y]
            options = []
            for h in weak:
                for j, k in combinations(tips, 2):
                    if nx.is_connected(g.subgraph([h, j, k])):
                        options.append({h, j, k})
            assert not any(
                len(i | j | k) == 9 and len(set(lows) & (i | j | k)) == 2 - (other == y)
                for i, j, k in combinations(options, 3)
            )
