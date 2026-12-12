"""Arithmetic controls independent of the observer reduction."""

from fractions import Fraction as F
import json
import unittest

import networkx as nx
import numpy as np

from ...row_13.local_response import study
from .model import PAIRS, UNIT, certificate, moments, words
from .network import resistance
from .read import RESULT


class Reference(unittest.TestCase):
    def test_three_site_reduction(self):
        g = nx.cycle_graph(5)
        g.add_edge(2, 5)
        r = resistance(g, [0, 2, 5])
        self.assertEqual(list(r.values()), [F(6, 5), F(11, 5), F(1)])
        short = resistance(g, [0, 2, 5], boundary=[1, 4])
        self.assertTrue(all(short[k] <= r[k] for k in r))
        self.assertEqual(short[0, 2], F(7, 6))

    def test_products(self):
        mu, (N, P) = moments()
        self.assertEqual(sum(sum(v) for v in P), 1)
        for i, j in PAIRS:
            a, b = i // 3, j // 3
            t, u = (1, 4, 1)[a], (1, 4, 1)[b]
            if a != b:
                # Conditional independence of slot choices between different groups.
                n = 6 - 3 * (t + u)
                p = 24 - 6 * (t + u)
                self.assertEqual(N[i, j], F(n, 486))
                self.assertEqual(P[i, j], F(p, 486))
            else:
                # Signed slot products in one triple of raw charges are
                # +1 if both colours or -3 for a lower with a colour, else zero.
                self.assertEqual(N[i, j], F(6 - 6 * (6 - t), 162))
                self.assertEqual(P[i, j], F(6 - 6 * t, 162))
        self.assertFalse(np.array_equal(np.outer(mu[0], mu[0]), N))

    def test_gram(self):
        _, (N, P) = moments()
        low = np.eye(9, dtype=object)
        high = low + np.full((9, 9), F(2), dtype=object)
        lo, hi = certificate(N - P, low, high)
        for d in (F(), F(1, 3), F(2)):
            G = low + np.full((9, 9), d)
            exact = F()
            for sector in [0, 1]:
                for w, q in words(sector, (1, 4, 1)):
                    exact += (-1) ** sector * w * (np.array(q) @ G @ q) / 18
            self.assertLessEqual(lo, exact)
            self.assertLessEqual(exact, hi)

    def test_common_shift_and_moving_field(self):
        # Evolve two full background copies, then subtract their readings.
        # The common shift has nonzero curl and changes field work.
        _, g = study.source()
        C, area = study.chart(g)
        C = C.astype(float)
        H = (C * (6 / np.array(area))) @ C.T
        pulse = np.zeros(len(H))
        edges = sorted(g.edges)
        pulse[edges.index((6, 7))] = 1
        E = np.stack((np.zeros(len(H)), pulse, C[:, 0], C[:, 0] + pulse))
        self.assertGreater(E[2] @ E[2], 0)
        f = E.copy()
        for _ in range(230):
            np.testing.assert_allclose(E[1] - E[0], E[3] - E[2], atol=1e-12)
            E, f = 2 * E - f - E @ H / 9, E

    def test_different_controls(self):
        data = json.loads(RESULT.read_text())
        m = data["level202"]["layouts"]
        for w in m:
            self.assertGreater(w["gradient_pair_N_minus_P"][0], w["means_control"][1])
            for p in w["probes"]:
                self.assertLess(p["gradient_N_minus_P"][1], 0)
        # Whole Level 1 work actually reverses sign between layouts.
        for i, w in enumerate(data["level1"]["layouts"]):
            n, p = w["neutral_positive"]
            self.assertEqual(w["contrast"][0] > 0, True)
            self.assertGreater(
                (2 * i - 1) * (F(n["gradient"]) - F(p["gradient"])), F(8, 1000)
            )
        r = data["level1"]["readings"][-1]
        self.assertEqual(r["initial"], 6)
        self.assertLess(abs(r["weighted"]), data["level1"]["weighted_scale"] // UNIT)
