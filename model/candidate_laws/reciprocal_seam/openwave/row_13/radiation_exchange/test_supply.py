"""Independent prices from exact circulating currents and explicit swaps."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
import unittest
import networkx as nx
import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_13.radiation_exchange import (
    supply,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.radiation_exchange.check import (
    verify,
)


def tree_prices(chart, curl, sites, words):
    # Solve all 81 electric problems by projection off the face cycles.
    endpoints = list(chart.seams)
    graph = nx.Graph(endpoints)
    tree = nx.bfs_tree(graph, 13, sort_neighbors=sorted).to_undirected()
    columns = sp.zeros(len(endpoints), len(sites))
    for j, site in enumerate(sites):
        path = nx.shortest_path(tree, site, 13)
        for a, b in zip(path, path[1:]):
            columns[endpoints.index((min(a, b), max(a, b))), j] = 1 if a < b else -1
    flows = columns * sp.Matrix(words).T
    base = sp.Matrix(curl.toarray().astype(int))[:, 1:]
    gram = base.T * base
    projected = flows - base * (gram.inv() * base.T * flows)
    assert base.T * projected == sp.zeros(26, len(words))
    return [F(projected[:, j].dot(projected[:, j]) / 18) for j in range(len(words))]


def swap_graph(words):
    ids = {tuple(row): i for i, row in enumerate(words)}
    adjacency = np.zeros((81, 81), dtype=int)
    for i, row in enumerate(words):
        for a, b in combinations(range(9), 2):
            x = row.copy()
            x[a], x[b] = x[b], x[a]
            j = ids.get(tuple(x))
            if j is not None and i != j:
                adjacency[i, j] = 1
    return adjacency


class TestSupply(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = json.loads((supply.HERE / "supply.json").read_text())
        data, _ = supply.old.source()
        rows = data["positive"]["rows"]
        chart, C, *_ = supply.spectrum.acquire.chart(1)
        words = [r["q"] for r in rows]
        cls.graph = swap_graph(words)
        cls.energies = defaultdict(list)
        start = tree_prices(chart, C, cls.r["start"], words)
        end = tree_prices(chart, C, cls.r["end"], words)
        assert start == [F(r["gradient"]) for r in rows]
        for i, x in enumerate(start):
            for j, y in enumerate(end):
                cls.energies[abs(x - y)].append([i, j])
        cls.base = sorted({j for i, j in cls.energies[0]})

    def test_prior_and_spectrum(self):
        verify(json.loads((supply.HERE / "spectrum.json").read_text())["coefficients"])
        self.assertEqual(supply.compute(), self.r)
        earlier = json.loads(supply.old.OUTPUT.read_text())
        self.assertEqual(self.base, earlier["vacuum"]["exact_ladder_resonant"])
        self.assertEqual(self.energies[0], self.r["unchanged_ladder"])
        self.assertNotIn(F(109, 250), self.energies)
        self.assertEqual(
            max(self.energies), F(self.r["largest_absolute_gradient_change"])
        )
        self.assertEqual(
            [r["ladder_upper_millionths"] for r in earlier["bounds"]],
            [5021078, 5044807],
        )

    def test_spectrum_of_graph(self):
        full = np.linalg.eigvalsh(self.graph)
        self.assertEqual(
            Counter(np.rint(full).astype(int)), {-4: 16, -1: 32, 2: 24, 5: 8, 8: 1}
        )
        small = self.graph[np.ix_(self.base, self.base)]
        self.assertTrue(np.all(small.sum(axis=0) == 5))
        self.assertEqual(small.sum(), self.r["directed_score_terms"])
        self.assertEqual(self.r["score_ceiling"], 5)
        self.assertEqual(
            self.r["necessary_to_exceed_seven"],
            dict(distinct_gaps=37, distinct_levels=10, equally_spaced_levels=38),
        )

    def test_all_tunings(self):
        sizes = Counter()
        for pairs in self.energies.values():
            sizes[len({j for i, j in pairs}.difference(self.base))] += 1
        self.assertEqual(sizes, {0: 1288, 1: 5103})
        peaks = []
        for i in set(range(81)) - set(self.base):
            ids = [*self.base, i]
            peaks.append(np.linalg.eigvalsh(self.graph[np.ix_(ids, ids)])[-1])
        bound = F(self.r["any_single_gap"]["score_ceiling"])
        self.assertGreater(max(peaks), 5.048)
        self.assertLess(max(peaks), float(bound))

    def test_changed_gap(self):
        change = self.r["changed_gap"]
        self.assertEqual(self.energies[F(change["supply_decrease"])], [[8, 8]])
        v = np.zeros(81, dtype=int)
        v[self.base] = 5
        v[8] = 2
        score = F(int(v @ self.graph @ v), int(v @ v))
        self.assertEqual(score, F(change["ideal_graph_quotient"]))
        self.assertGreater(score, 5)


if __name__ == "__main__":
    unittest.main()
