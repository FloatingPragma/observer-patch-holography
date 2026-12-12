"""Independent divergence, bridge and Collider comparisons."""

import json
import subprocess
import unittest
from fractions import Fraction as F
from itertools import combinations

import networkx as nx

from ..replay import ENGINE, GRID, HERE
from .check import RAW


class Separation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = json.loads(RAW.read_bytes())
        chart = HERE.parent / "unconditional_breakup/receipt.json"
        cls.g = nx.Graph(json.loads(chart.read_bytes())["edges"])

    def test_prices(self):
        q = [0, 1, 1, 1, 0, -3, -3]
        for r in self.record["preparations"] + [self.record["relabel"]]:
            signs = dict.fromkeys(self.g, 0)
            value = 0
            for a, b, x in r["fields"]:
                self.assertTrue(self.g.has_edge(a, b))
                signs[a] += x
                signs[b] -= x
                value += x * x
            labels = dict(r["labels"])
            self.assertTrue(all(v == q[labels.get(i, 0)] for i, v in signs.items()))
            self.assertEqual(F(value, 18), F(r["cost"]))
        n, p = self.record["preparations"]
        self.assertEqual(
            F(p["cost"]) - F(n["cost"]), -6 * F(self.record["transfer"]["angle"])
        )
        self.assertEqual(F(n["gradient"]), F(n["cost"]))
        self.assertLess(F(p["gradient"]), F(p["cost"]))

    def test_every_direction(self):
        # Rebuild the available settings from ownership, including listening
        # to a path sum across both internal edges of a connected triple.
        tx, rx = [], []
        for t in self.record["groups"]:
            sub = self.g.subgraph(t)
            paths = [
                nx.shortest_path(sub, a, b)
                for a, b in combinations(t, 2)
                if nx.has_path(sub, a, b)
            ]
            tx.append(paths)
            receivers = [list(sorted(e)) for e in self.g.edges(t)]
            rx.append(receivers + [p for p in paths if len(p) > 2])
        jobs = [
            dict(send=p, listen=q)
            for i, j in [(0, 1), (0, 2), (1, 0), (2, 0)]
            for p in tx[i]
            for q in rx[j]
        ]
        self.assertEqual(len(jobs), 33)
        # Exact all-wait check by edge deletion, separate from the curl check.
        for row in jobs:
            send, listen = [
                {tuple(sorted((a, b))) for a, b in zip(v, v[1:])} for v in row.values()
            ]
            self.assertFalse(send & listen)
            silent = send if 12 in row["send"] else listen
            for a, b in silent:
                reduced = self.g.copy()
                reduced.remove_edge(a, b)
                self.assertFalse(nx.has_path(reduced, a, b))
        jobs.append(dict(send=[4, 8], listen=[14, 17]))
        packet = dict(width=2, times=3, jobs=jobs)
        out = json.loads(
            subprocess.check_output(
                ["node", HERE / "listen.mjs", ENGINE], input=json.dumps(packet).encode()
            )
        )
        self.assertEqual(
            sorted(out["edges"]),
            [list(e) for e in sorted(tuple(sorted(e)) for e in self.g.edges)],
        )
        for row in out["reads"][:-1]:
            self.assertEqual(row["opening"], [0] * 4)
            self.assertEqual(row["weighted"], 0)
        self.assertEqual(out["reads"][-1]["opening"][1], -2 * GRID // 87)
