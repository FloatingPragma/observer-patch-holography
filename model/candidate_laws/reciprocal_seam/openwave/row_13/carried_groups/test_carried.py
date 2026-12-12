"""Independent price enumeration, registered swap histories and field quadrature."""

from fractions import Fraction
from itertools import combinations, product
import json

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.carried_groups import (
    measure as s,
)

R = json.loads((s.HERE / "result.json").read_text())
t, c, area, D, *_ = s.source.chart(1)
C = c.toarray()
G = nx.Graph(t.seams)
green = np.linalg.pinv((D @ D.T).toarray())


def test_replay():
    assert s.run() == R


def test_detached():
    for row in R["layouts"]:
        target = row["reference"]
        (w, b, x, y), pairs = s.m.LAYOUTS[row["layout"]]
        rest = {b, x, *sum(pairs[1:], ())}
        free = sorted(set(G) - rest - {y})
        # Enumerate by pair instead of central vertex.
        choices = []
        remote = {u for u in free if not set(G[u]).intersection(rest)}
        for i, j in combinations(sorted(remote), 2):
            a, h = set(G[i]), set(G[j])
            for z in ((a | h) if j in a else (a & h)) & remote - {i, j}:
                choices.append([z, i, j])
        assert len(choices) == target["count"]
        for r, stores in enumerate(target["costs"]):

            def score(trip):
                z, i, j = trip
                q = np.zeros(80)
                q[[i, j, *sum(pairs[1:], ())]] = 1
                q[[x if r >= 2 else z, y if r % 2 else b]] = -3
                return q @ green @ q / 18

            base = score([w, *pairs[0]])
            v = [score(p) - base for p in choices]
            assert abs(min(v) - float(Fraction(stores["lowest"]))) < 1e-12
            assert abs(min(map(abs, v)) - abs(float(Fraction(stores["gap"])))) < 1e-12
            assert (
                abs(score(stores["closest"]) - base - float(Fraction(stores["gap"])))
                < 1e-12
            )
            assert (
                abs(
                    score(target["connected"])
                    - base
                    - float(Fraction(stores["matched"]))
                )
                < 1e-12
            )
            if row["layout"] == "A" and r >= 2:
                assert (
                    abs(score(target["connected"]) - base)
                    < [0.018, 0.01][r - 2]
                    < min(map(abs, v))
                )
            if target["detached"] and r >= 2:
                assert (
                    abs(score(target["connected"]) - score(target["detached"])) < 1e-13
                )


def test_real_field_and_cut():
    for row in R["layouts"]:
        layout = s.m.LAYOUTS[row["layout"]]
        (a, b, x, y), pairs = layout
        source = {a, *pairs[0]}
        Q = np.array(s.m.src.prior.Q)

        def replay(path, first, side):
            stock = np.zeros(80, int)
            stock[list(sum(pairs, ()))] = 1
            stock[[a, b]] = 6
            E = D.T @ green @ Q[stock]
            phi = np.zeros(len(area))
            marks = [a, *pairs[0]]
            for i, j, bit in [(a, x, first), (b, y, side)]:
                stock[i], stock[j] = (4, 5) if bit else (5, 4)
                E[t.seams.index(tuple(sorted((i, j))))] += (
                    3 * bit * (1 if i < j else -1)
                )

            def work():
                return (E @ E + phi @ (phi / area) - E @ C @ (phi / area) / 3) / 18

            baseline = work()
            trail = []
            costs = []
            cut = []
            for edges in path:
                phi -= C.T @ E / 3
                E += C @ (phi / area) / 3
                assert len(set(sum(map(list, edges), []))) == 2 * len(edges)
                for i, j in edges:
                    assert G.has_edge(i, j)
                    if (i in source) != (j in source):
                        u, v = (i, j) if i in source else (j, i)
                        assert stock[u] and not stock[v]
                        cut.append(int(Q[stock[u]]))
                    d = Q[stock[j]] - Q[stock[i]]
                    E[t.seams.index(tuple(sorted((i, j))))] += d * (1 if i < j else -1)
                    stock[[i, j]] = stock[[j, i]]
                    marks = [j if u == i else i if u == j else u for u in marks]
                assert max(abs(D @ E - Q[stock])) < 1e-11
                trail.append(marks)
                costs.append((work() - baseline) * R["unit"])
            assert sorted(cut) == sorted([1, 1, 0 if first else -3])
            assert source.isdisjoint(marks)
            return np.array(costs), trail

        # Reprice every candidate by direct time propagation.
        programs = list(s.routes(G, layout))
        grouped = [[], []]
        for index, (first, side) in enumerate(product(range(2), repeat=2)):
            rec = row["samples"][index]
            for j, path in enumerate(row["moves"]):
                v, log = replay(path, first, side)
                assert log == row["locations"][j]
                assert max(abs(v - rec["bills"][j])) < 0.501
                no_idle, _ = replay(path[:4] + path[-1:], first, side)
                assert abs(max(no_idle) - rec["five"][j]) < 0.501
            if first:
                v, _ = replay(row["drain"], first, side)
                assert max(abs(v - row["drain_costs"][side])) < 0.501 and max(v) < 0
            for j in (0, 1):
                costs = [
                    max(0, max(replay(path, first, side)[0]))
                    for split, path in programs
                    if split == j
                ]
                grouped[j].append(costs)
                assert abs(min(costs) - rec["floor"][j]) < 0.501
        for j in (0, 1):
            assert abs(np.max(grouped[j], axis=0).min() - row["common"][j]) < 0.501
