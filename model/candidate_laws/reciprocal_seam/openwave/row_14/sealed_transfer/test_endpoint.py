"""Small exact cross-checks and held comparisons for the sealed transfer."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import unittest

import networkx as nx
import numpy as np

from .floor import minimum, partitions
from .pulses import least_current, transpose

HERE = Path(__file__).resolve().parent
SAVED = json.loads((HERE / "readings.json").read_text())


class Endpoints(unittest.TestCase):
    def test_flow_and_unequal_division(self):
        # Two alternate branches make splitting the raw three cheaper.
        g = nx.Graph([(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)])
        D = nx.incidence_matrix(g, oriented=True).toarray()
        exact = min(
            sum(v * v for v in f)
            for f in product(range(-3, 4), repeat=5)
            if tuple(D @ f) == (-3, 0, 0, 3)
        )
        self.assertEqual(least_current(g, 0, 3), exact)
        self.assertLess(exact, 9 * nx.shortest_path_length(g, 0, 3))

    def test_return_and_reverse_with_nonblank_relays(self):
        g = nx.path_graph(5)
        edges = sorted(g.edges)
        route, word = transpose(g, {e: k for k, e in enumerate(edges)}, 0, 4)
        material = [-3, 1, -3, 1, 0]
        field = [F(1, 9), F(-1, 2), F(2, 3), F(3, 11)]

        def price():
            return sum(x * x for x in field) / 18

        old = price()
        expected = sum(field[k] * sign for k, sign in route) / 3 + F(4, 2)
        for outputs, increment in (([0, 1, -3, 1, -3], expected), ([-3, 1, -3, 1, 0], F())):
            for s in word:
                i, j = edges[s]
                field[s] += material[j] - material[i]
                material[i], material[j] = material[j], material[i]
            self.assertEqual(material, outputs)
            self.assertEqual(price() - old, increment)

    def test_search_against_exhaustion(self):
        n = 11
        R = np.array([[abs(i - j) for i in range(n)] for j in range(n)], dtype=object)
        result = minimum(R, 1, 1, R)
        triples = list(partitions(tuple(range(9))))
        self.assertEqual(len(set(triples)), 280)
        direct = []
        for p in range(n):
            for sites in combinations([j for j in range(n) if j != p], 9):
                exterior = sum(abs(v - p) for v in sites)
                internal = min(
                    sum(2 * (sites[c] - sites[a]) for a, b, c in groups) for groups in triples
                )
                direct.append(F(3 * exterior + internal, 54))
        self.assertEqual(result["minimum_work"], min(direct))
        self.assertEqual(result["layouts"], 280 * len(direct))

    def test_signs_without_choice_of_return_weights(self):
        for k, row in enumerate(SAVED["releases"]):
            x = row["transfers"]["separate_cuts"]
            self.assertGreater(F(x["any_integral_terminal_bound"]["min_event"]), F(23, 1000))
            self.assertGreater(
                F(x["arbitrary_timing_endpoint_bound"]["destination_and_lower_feedback"]),
                F(92, 1000),
            )
            lo, hi = map(F, row["closing_control"]["all_wait_change"])
            self.assertLess(lo, hi)
            self.assertTrue(lo > 0 if k == 0 else hi < 0)
            self.assertEqual(len(row["transfers"]["direct_negative_trials"]), 2 * k)
            for item in row["transfers"]["direct_negative_trials"]:
                self.assertLess(F(item["at_any_wait_upper"]), 0)

    def test_ring_counts(self):
        data = json.loads((HERE.parent / "partner_profile/readings.json").read_bytes())
        g = nx.Graph(data["surveys"]["level1"])
        for k, row in enumerate(SAVED["releases"]):
            sites = [6, 20, [9, 7][k], 10, 11, 36, 37, 39, 78]
            summed = 0
            choices = row["apertures"]["all_wait_candidates"]
            for i, (*pos, lone) in enumerate(product(range(3), repeat=4)):
                fields = dict.fromkeys(sites, 1)
                for j in range(3):
                    fields[sites[3 * j + pos[j]]] = 0 if j == lone else -3
                answers = {sum(fields.get(u, 0) for u in {c, *g[c]}) for c in choices[i]}
                self.assertEqual(len(answers), 1)
                summed += answers.pop()
            self.assertEqual(summed, [-109, -88][k])
            self.assertEqual(row["apertures"]["all_wait_through_one"], 2 * [str(F(summed, 243))])

    def test_charged_products(self):
        unrestricted, clear = SAVED["mobile_positive"]
        self.assertEqual(unrestricted["layouts"], 4610177908336000)
        self.assertEqual(clear["layouts"], 3351479361286000)
        for work in clear["signal_bounds"]:
            self.assertGreater(min(map(F, work["neutral_input_gaps"])), F(14, 1000))
        self.assertGreater(F(clear["signal_bounds"][0]["lower_work"]), F(68488, 100000))


if __name__ == "__main__":
    unittest.main()
