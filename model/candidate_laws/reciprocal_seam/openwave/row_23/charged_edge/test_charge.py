"""Rebuild prices and expected terminal counts without the ground inverse."""

import json
import unittest

import networkx as nx
import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_23.charged_edge import (
    study as app,
)


class TestCharge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = json.loads((app.HERE / "result.json").read_text())
        t, c, a, d, graph, _ = app.geometry()
        cls.graph = graph
        cls.d = d
        cls.idx = [t.seams.index(e) for e in app.SEAMS]
        # Tree flow for every site and exact charge assignment. Remove its
        # circulation by least squares, independently of the grounded prices.
        paths = nx.single_source_shortest_path(graph, 17)
        tree = np.zeros((105, 80))
        for site, path in paths.items():
            for u, v in zip(path, path[1:]):
                tree[t.seams.index((min(u, v), max(u, v))), site] = 1 if v < u else -1
        cls.steady = tree - c @ np.linalg.lstsq(c, tree, rcond=None)[0]
        np.testing.assert_allclose(c.T @ cls.steady, 0, atol=1e-12)
        cls.duty = np.eye(105)[cls.idx] * 3
        cls.c = c
        cls.a = a

    def test_replay(self):
        self.assertEqual(app.compute(), self.r)

    def test_work_and_forecast(self):
        for bank in self.r["banks"]:
            ref = next(r for r in bank["rows"] if r["site"] == 56)
            for row in bank["rows"]:
                pre = np.zeros(80)
                pre[[1, 10, 25]] = -3
                pre[[0, 2, 4, 5, 6, 7, 8, bank["return_site"], row["site"]]] = 1
                J = np.array(app.BITS) @ self.duty
                electric = (pre + J @ self.d.T) @ self.steady.T
                np.testing.assert_allclose(
                    electric @ self.d.T, pre + J @ self.d.T, atol=2e-12
                )
                prices = np.sum(electric**2, axis=1) / 18
                np.testing.assert_allclose(
                    prices, np.array(row["edges"]) / app.UNIT, rtol=0, atol=6e-11
                )
                # Blind to both of the held energies when choosing the winner.
                forecast = (
                    np.array(ref["edges"]) + np.array(app.BITS) @ row["incident"]
                ) / app.UNIT
                self.assertEqual(np.argmin(forecast), np.argmin(prices))
                np.testing.assert_allclose(
                    forecast - forecast[0], prices - prices[0], atol=4e-10, rtol=0
                )
                k = int(np.argmin(prices))
                self.assertEqual(int(self.r["words"][k]), row["word"])
                # Real charge swap once, then compare c5 work with all residuals
                # included. Project the output to obtain its low-energy edge.
                E = electric[[2, 3, 6, 7]]
                new = E - self.duty[1]
                w = np.sum(new**2 - E**2, axis=1) / 18
                self.assertAlmostEqual(
                    w.mean(), row["unfiltered_swap_mean"] / app.UNIT, places=9
                )
                self.assertAlmostEqual(
                    w[[2, 3, 6, 7].index(k)], row["edge_swap_mean"] / app.UNIT, places=9
                )
                final = electric[k] - self.duty[1]
                final -= self.c @ np.linalg.lstsq(self.c, final, rcond=None)[0]
                self.assertAlmostEqual(
                    final @ final / 18, row["after"] / app.UNIT, places=9
                )

    def test_counts_and_free_waits(self):
        k, U = eigh(self.c.T @ self.c, np.diag(self.a))
        k, U = k[1:], U[:, 1:]
        om = np.sqrt(k * (1 - k / 36))
        self.assertGreater(2 * om.min(), 2.1472)
        pulses = np.vstack((np.array(app.BITS) @ self.duty, -self.duty[1]))
        x = (pulses @ self.c @ U) / k
        p = np.zeros_like(x)
        data = self.r["calibration"]
        expected = (
            np.r_[
                8 * np.array(data["word_edge_per_launch"]),
                data["second_edge_given_first"],
            ]
            / app.UNIT
        )
        for n in range(1025):
            if n in [0, 1, 13, 150, 151, 1024]:
                mean = ((p - k * x / 6) ** 2 + (om * x) ** 2) / (36 * om)
                np.testing.assert_allclose(
                    np.exp(-mean.sum(axis=1)), expected, atol=5e-10, rtol=0
                )
            p -= k * x / 3
            x += p / 3
        self.assertLess(
            1056 * (23 / 24) ** self.r["trials_per_placement"],
            self.r["miss_probability_upper"],
        )
        self.assertLess(self.r["miss_probability_upper"], 0.01)

    def test_controls(self):
        actual, changed = self.r["banks"]
        rows = {r["site"]: r for r in actual["rows"]}
        self.assertEqual(rows[28]["distance"], rows[67]["distance"])
        self.assertEqual(rows[28]["swap_ratio"], 1)
        self.assertGreater(rows[67]["swap_ratio"], 3.7)
        self.assertFalse(changed["switched"])
        self.assertEqual(
            [
                r["site"]
                for r in actual["rows"]
                if r["edge_ratio"] and r["edge_ratio"] > 1
            ],
            [45, 64, 65, 67],
        )
        for bank in (actual, changed):
            ref = next(r for r in bank["rows"] if r["site"] == 56)
            for row in bank["rows"]:
                # Every launch word considered by itself gives unit gain.
                for i in (0, 1, 4, 5):
                    observed = (row["edges"][i] - row["edges"][i + 2]) - (
                        ref["edges"][i] - ref["edges"][i + 2]
                    )
                    self.assertLessEqual(abs(observed + row["incident"][1]), 3)
                margin = abs(ref["edges"][7] - ref["edges"][6] + row["incident"][2])
                self.assertGreater(margin, 8 * app.EPS * app.UNIT)


if __name__ == "__main__":
    unittest.main()
