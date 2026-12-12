"""Independent primal least squares, with explicit currents instead of dual voltages."""

from fractions import Fraction
import json
import unittest

import networkx as nx
import numpy as np

from ..model import words
from .check import OUTPUT, SCALE, survey


class Floors(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src, cls.owners, cls.g = survey()
        cls.laws = json.loads(OUTPUT.read_bytes())["layouts"]

    def test_primal(self):
        for row in self.laws:
            distance = nx.multi_source_dijkstra_path_length(
                self.g, row["sites"], cutoff=5
            )
            for layer in row["cuts"]:
                n = layer["distance"]
                sites = row["sites"] + sorted(
                    v for v, d in distance.items() if 0 < d <= n
                )
                self.assertEqual(len(sites), layer["owners"])
                edges = list(self.g.edges(sites))
                edges.extend(
                    (v, None) for v in sites for j in self.owners[v].peers if j is None
                )
                D = np.array(
                    [[int(x == a) - int(x == b) for a, b in edges] for x in sites]
                )
                responses = np.linalg.lstsq(D, np.eye(len(sites)), rcond=None)[0]
                np.testing.assert_allclose(
                    D @ responses, np.eye(len(sites)), atol=2e-13
                )
                for sector in [0, 1]:
                    q = np.zeros((len(sites), 81, 8))
                    w = np.zeros(81)
                    for k, (weight, x) in enumerate(words(sector, (1, 4, 1))):
                        q[:9, k, :] = np.reshape(x, (9, 1))
                        w[k] = float(weight)
                    if n:
                        for j, p in enumerate(row["returns"]):
                            q[sites.index(p), :, j] = -3 * sector
                    X = responses @ q.reshape(len(sites), -1)
                    costs = np.sum(X**2, axis=0).reshape(81, 8) / 18
                    if sector and n == 0:
                        first = costs[:, 0]
                    if sector and n == 1:
                        self.assertTrue(np.all(costs.min(axis=1) > first))
                        np.testing.assert_allclose(
                            costs.min(axis=1) - first,
                            np.array(row["charged"]["increments"]).mean(axis=1) / SCALE,
                            atol=6e-9,
                            rtol=0,
                        )
                    for width, label in [(3, "three"), (8, "eight")]:
                        reported = layer[label][sector]
                        direct = w @ costs[:, :width].min(axis=1)
                        self.assertAlmostEqual(
                            direct, sum(reported) / (2 * SCALE), delta=6e-9
                        )

    def test_three_fixed_probes(self):
        for w, bank in zip(self.laws, self.src["layouts"]):
            A, B, d = map(Fraction, w["nine"])
            self.assertEqual(A - B, d)
            self.assertTrue(0 < d < Fraction(1, 4))
            self.assertGreater(Fraction(w["charged"]["average"]), d)
            for probe in bank["probes"]:
                n = Fraction(bank["gradient_N_P"][0][0], SCALE)
                p = n - Fraction(probe["gradient_N_minus_P"][1], SCALE)
                self.assertGreater(n, A)
                self.assertGreater(p, B + Fraction(1, 4))

    def test_same_measurement_rule(self):
        for row, turn in zip(self.laws, [4, 5]):
            for d, layer in enumerate(row["cuts"]):
                self.assertGreater(layer["gap_eight"][0], 0)
                self.assertEqual(d >= turn, layer["gap_three"][1] < 0)
                self.assertEqual(layer["three"][0], layer["eight"][0])
