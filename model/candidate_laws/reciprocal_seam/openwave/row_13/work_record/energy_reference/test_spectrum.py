"""Cross-check vacuum branches by direct modal propagation and exact shell counts."""

from fractions import Fraction as F
from math import exp, factorial
import json
import unittest

import networkx as nx
import numpy as np

from . import check as c


class TestSpectrum(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.g = c.source()
        cls.d = json.loads(c.DETECTOR.read_bytes())
        cls.r = json.loads(c.OUTPUT.read_bytes())
        cls.words = list(c.sharp_words(1))
        C, k = c.pairs.chart(cls.g)
        cls.C = C.astype(float)
        cls.area = np.array(k) / 6

    def test_vacuum_detector(self):
        # Project the tree currents directly off the electric gradient, then
        # evolve the mode differences with a free rotation and the loop kicks.
        C = self.C
        K = C / np.sqrt(self.area)
        lam, U = np.linalg.eigh(K @ K.T)
        lam = lam[-26:]
        U = U[:, -26:]
        omega = np.sqrt(lam * (1 - lam / 36))
        self.assertGreater(2 * omega[0], 2.1472)
        self.assertGreater(2 * omega[-1], 5.076)
        edges = sorted(self.g.edges)
        tree = nx.bfs_tree(self.g, 13, sort_neighbors=sorted).to_undirected()
        ids = [i for i, _ in self.d["weights"]]
        E = np.zeros((len(ids), 26))
        for m, idx in enumerate(ids):
            for site, q in zip(self.d["occupied"], self.words[idx], strict=True):
                path = nx.shortest_path(tree, site, 13)
                for a, b in zip(path, path[1:]):
                    E[m] += (
                        (1 if a < b else -1) * q * U[edges.index(tuple(sorted((a, b))))]
                    )
        loops = np.array(json.loads(c.LOOPS.read_bytes()))
        B = np.zeros_like(E)
        for t in range(11):
            E += loops[:, t, :] @ C[:, :26].T @ U
            if t < 10:
                B -= E * np.sqrt(lam) / 3
                E += B * np.sqrt(lam) / 3
        e = E[:, None, :] - E[None, :, :]
        b = B[:, None, :] - B[None, :, :]
        visibility = np.exp(
            -np.sum((e**2 + b**2 - e * b * np.sqrt(lam) / 3) / (72 * omega), axis=2)
        )
        words = np.array(self.words)[ids]
        graph = np.count_nonzero(words[:, None, :] != words[None, :, :], axis=2) == 2
        self.assertGreater(np.linalg.eigvalsh(graph.astype(float))[-1], 7)
        actual = np.linalg.eigvalsh(graph * visibility)[-1]
        self.assertLess(actual, 6.954)
        v = np.array(self.r["vacuum"]["positive_vector"], float)
        self.assertTrue(np.all((graph * visibility) @ v <= 6.954 * v))
        print("Vacuum score operator", actual)

    def test_vacuum_resonances(self):
        # Solve by least squares without the integral ground inverse.
        D = nx.incidence_matrix(
            self.g, nodelist=range(80), edgelist=sorted(self.g.edges), oriented=True
        ).toarray()

        def values(sites):
            rhs = np.zeros((80, 81))
            rhs[sites] = np.asarray(self.words).T
            E = np.linalg.lstsq(D, rhs, rcond=None)[0]
            return np.sum(E * E, axis=0) / 18

        G = values(self.data["positive"]["sites"])
        H = values(self.d["occupied"])
        resonant = np.flatnonzero(np.any(np.abs(H[:, None] - G) < 1e-11, axis=1))
        self.assertLess(np.max(abs(H[:, None] - G)), 0.436)
        self.assertEqual(resonant.tolist(), self.r["vacuum"]["exact_ladder_resonant"])
        self.assertGreater(min(H) - max(G) + 2.1472, 1.762)

    def test_tail(self):
        step = F(1, 400)
        mu = F(self.r["launch_mean_quanta_upper"])
        self.assertLess(mu, F(8, 10**8))
        p = F(self.r["tail"]["weight"])
        for case in self.r["tail"]["tail_witnesses"]:
            n, k = case["output_count"], case["input_minimum"]
            target = F(case["target_probability_lower"])
            available = F(case["available_probability_upper"])
            self.assertGreater(target, available)
            self.assertGreater(
                float(p * step**n / factorial(n)) * exp(-float(step)), float(target)
            )
            self.assertEqual(available, mu**k / factorial(k))
        for row in self.r["bounds"]:
            e = float(mu / F(row["split_probability"]))
            self.assertLess(
                6.954 + 16 * np.sqrt(e) + 8 * e,
                row["small_supply_upper_millionths"] / 1e6,
            )


if __name__ == "__main__":
    unittest.main()
