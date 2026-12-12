"""Check the appointment comparison using charge products and current solves."""

import json
import unittest
from fractions import Fraction as F
from itertools import combinations

import networkx as nx
import numpy as np

from ...model import words
from .check import OUTPUT, floor


class Fixed(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, cls.owners, cls.g = floor.survey()
        cls.d = json.loads(OUTPUT.read_text())

    def test_opening_products(self):
        for row in self.d["layouts"]:
            for trial in row["clocks"]:
                nodes = row["sites"] + [trial["probe"]]
                t = self.g.subgraph(nodes)
                dist = dict(nx.all_pairs_shortest_path_length(t))

                def price(q):
                    return -sum(
                        q[a] * q[b] * dist[u][v]
                        for (a, u), (b, v) in combinations(enumerate(nodes), 2)
                    )

                totals = [F(), F()]
                allgaps = []
                for (p, n), (r, y) in zip(
                    words(0, (1, 4, 1)), words(1, (1, 4, 1)), strict=True
                ):
                    self.assertEqual(p, r)
                    a = price(n + [0])
                    b = price(y + [-3])
                    totals[0] += p * a / 18
                    totals[1] += p * b / 18
                    allgaps.append(a - b)
                self.assertEqual(list(map(str, totals)), [trial["N"], trial["P"]])
                self.assertEqual(allgaps, trial["phase_108"])

    def test_site_selection(self):
        banks = []
        for row in self.d["layouts"]:
            s = row["sites"]
            v = s + sorted(
                set(nx.multi_source_dijkstra_path_length(self.g, s, cutoff=5)) - set(s)
            )
            edges = list(self.g.edges(v))
            edges.extend(
                (x, None) for x in v for _ in range(self.owners[x].peers.count(None))
            )
            D = np.array([[int(x == a) - int(x == b) for a, b in edges] for x in v])
            weights = np.array([float(p) for p, _ in words(1, (1, 4, 1))])
            q = np.zeros((len(v), 81, 8))
            for i, (_, z) in enumerate(words(1, (1, 4, 1))):
                q[:9, i, :] = np.array(z)[:, None]
            for j, x in enumerate(row["returns"]):
                q[v.index(x), :, j] = -3
            current = np.linalg.lstsq(D, q.reshape(len(v), -1), rcond=None)[0]
            P = (current**2).sum(axis=0).reshape(81, 8) / 18
            banks.append(P)
            for case in row["cases"]:
                price = P[:, : case["count"]]
                fixed = (weights @ price).min()
                flex = weights @ price.min(axis=1)
                self.assertAlmostEqual(
                    fixed - flex, np.mean(case["gain"]) / floor.SCALE, delta=6e-9
                )
                self.assertEqual((weights @ price).argmin(), case["fixed_index"])
                self.assertLess(case["fixed"][1], 0)
        for rule in self.d["shared"]:
            both = sum(banks)[:, : rule["count"]]
            actual = both[np.arange(81), rule["indices"]]
            np.testing.assert_allclose(actual, both.min(axis=1), atol=2e-12, rtol=0)
