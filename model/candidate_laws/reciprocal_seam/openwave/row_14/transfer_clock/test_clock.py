"""Separate checks of the signed phase, source profile and clock offsets."""

import cmath
from fractions import Fraction as F
from itertools import product
import json
import unittest

import networkx as nx
import numpy as np

from .gate import calibration, compare
from .read import BASIS, HERE, bank, cam


class Clock(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads((HERE / "clock.json").read_bytes())
        cls.source = json.loads(BASIS.read_bytes())
        cls.graph = cam.inventory(cam.camera.load_camera())

    def test_pointer(self):
        # A mode at the universal spectral ceiling. Integrate both unitaries
        # separately in the initial electric coordinate, before taking a ratio.
        lam = 9
        var = 18 * lam / (2 * np.sqrt(lam * (1 - lam / 36)))
        nodes, weights = np.polynomial.hermite.hermgauss(64)
        for k in [-5, 0, 2]:
            for d in [-3, 1, 3]:
                x = k + np.sqrt(2 * var) * nodes
                early = np.exp(-1j * (x + d) ** 2 / 108)
                late = np.exp(-1j * x**2 / 108)

                def signal(z, copy=False):
                    def detector(s):
                        if copy:
                            # Orthogonal arrival times retained in another register.
                            law = (abs(early) ** 2 + abs(late) ** 2) / 4
                        else:
                            law = abs(early + s * z * late) ** 2 / 4
                        return weights @ law / np.sqrt(np.pi)

                    self.assertAlmostEqual(detector(1) + detector(-1), 1)
                    return detector(1) - detector(-1)

                result = signal(1) + 1j * signal(1j)
                exact = compare({0: k}, {0: d})
                self.assertAlmostEqual(
                    cmath.phase(result), float(exact.phase), places=13
                )
                self.assertGreater(abs(result) * 10**6, exact.visibility_ppm_lower)
                self.assertEqual(signal(1, True) + 1j * signal(1j, True), 0)

    def test_tilt(self):
        for w, source in zip(self.rows["layouts"], self.source["layouts"], strict=True):
            sites = w["sites"]
            p = source["probe"]
            tree = self.graph.subgraph(sites + [p])
            edges = sorted(tuple(sorted(e)) for e in tree.edges)
            # Gradient of a potential localized at the outside receiver.
            tilt = {(a, b): F(int(a == p) - int(b == p), 60) for a, b in edges}
            inferred, _ = calibration(self.graph, edges, tilt)
            corrected = bank(tree, sites, p, tilt, inferred)
            nominal = w["banks"][str(p)]
            self.assertEqual(corrected["mean_P_minus_N"], nominal["mean_P_minus_N"])
            self.assertEqual(
                corrected["phase_probabilities"], nominal["phase_probabilities"]
            )
            self.assertTrue(
                all(
                    F(a[0]) - F(b[0]) == F(1, 20)
                    for a, b in zip(corrected["words"], nominal["words"], strict=True)
                )
            )

    def test_word_by_word(self):
        # Independent tree pricing formula ||E||² = −Σ_{a<b} q_a q_b d(a,b).
        for w in self.rows["layouts"]:
            sites = w["sites"]
            for p, b in w["banks"].items():
                t = self.graph.subgraph(sites + [int(p)])
                dist = dict(nx.all_pairs_shortest_path_length(t))
                prices = []
                for *slots, j in product(range(3), repeat=4):
                    values = []
                    for positive in [False, True]:
                        q = dict.fromkeys(sites, 1)
                        q[int(p)] = -3 * int(positive)
                        for k, v in enumerate(slots):
                            q[sites[3 * k + v]] = -3 * int((k == j) == positive)
                        values.append(
                            -sum(
                                q[x] * q[y] * dist[x][y] for x in q for y in q if x < y
                            )
                        )
                    prices.append(F(values[0] - values[1], 108))
                self.assertEqual(prices, [F(a[0]) for a in b["words"]])
                self.assertLess(max(map(abs, prices)), 1)
                self.assertGreaterEqual(b["minimum_visibility_ppm"], 398217)

    def test_obstruction(self):
        fit = self.rows["shared_exit_fit"]
        self.assertEqual(F(fit["mixed"]), F(1, 6))
        self.assertEqual(F(fit["max_error_floor"]), F(1, 24))
        prices = []
        for row in self.rows["layouts"]:
            terms = []
            for b in row["banks"].values():
                data = [(F(a), F(p)) for a, p in b["phase_probabilities"]]
                self.assertEqual(sum(p for _, p in data), 1)
                terms.append(-6 * sum(a * p for a, p in data))
            self.assertEqual(terms[2], terms[0])
            prices.append(terms)
        self.assertEqual(prices, [[F(19, 18), F(8, 9), F(19, 18)], [F(53, 54)] * 3])


if __name__ == "__main__":
    unittest.main()
