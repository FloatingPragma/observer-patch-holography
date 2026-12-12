"""Independent exact prices, placement counts and sharp-sector checks."""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import networkx as nx
import numpy as np

from . import compare as a


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = json.loads((a.HERE / "result.json").read_bytes())
        cls.g, cls.m = a.c.input_sphere()
        cls.D = np.array(
            [
                [nx.shortest_path_length(cls.g, i, j) for j in range(80)]
                for i in range(80)
            ]
        )
        cls.x = a.configs()

    def test_core(self):
        F0 = self.r["floors"]
        tracks = []
        for name, fam in a.families(self.g):
            self.assertEqual(len(fam), F0[name]["supports"])
            supports = set(fam)
            for t in F0[name]["records"]:
                b, j = t["lower"]
                sites = sorted(t["colours"] + t["upper"] + [b])
                self.assertIn(tuple(sites), supports)
                self.assertGreaterEqual(min(self.D[j, sites]), t["clearance"])
                # Work directly from oriented gradients.
                u = self.m.exact[:, t["colours"]].sum(axis=1) - 3 * (
                    self.m.exact[:, b] + self.m.exact[:, j]
                )
                energy = F(
                    sum((u[i] - u[k]) ** 2 for i, k in self.g.edges), 18 * self.m.den**2
                )
                self.assertLessEqual(t["minimum_lo"], energy * 10**9)
                self.assertGreaterEqual(t["minimum_hi"], energy * 10**9)
                if t["clearance"] == 4:
                    tracks.append(tuple(sites))
        self.assertLess(
            self.r["launches"][1]["N_mean"], F0["one_gap"]["records"][3]["minimum_lo"]
        )

    def test_direct_scan(self):
        # No all-colour expansion. Compare every placement on two supports.
        tracks = [tuple(sorted(a.c.PATH[:9])), (53, 54, 55, 57, 72, 73, 77, 78, 79)]
        with TemporaryDirectory() as tmp:
            exe = Path(tmp) / "floor"
            subprocess.run(
                ["c++", "-std=c++17", str(a.HERE / "floor.cpp"), "-o", str(exe)],
                check=True,
            )
            rows = a.scan(self.m, self.D, tracks, exe)
        best = [F(100)] * 5
        for x in tracks:
            for z in combinations(x, 6):
                for b in set(x) - set(z):
                    for j in set(self.g) - set(x):
                        limit = min(5, min(self.D[j, list(x)]))
                        best[limit - 1] = min(best[limit - 1], self.m.work((z, (b, j))))
        for i, t in enumerate(rows):
            self.assertLessEqual(t["minimum_lo"], min(best[i:]) * 10**9)
            self.assertGreaterEqual(t["minimum_hi"], min(best[i:]) * 10**9)

    def test_launch(self):
        for d in self.r["launches"]:
            w = a.c.weight(d["duty_x2"])
            mean = sum(self.m.work(x) * w[k] for x, k in zip(self.x, a.c.KEYS))
            self.assertEqual(a.scale(mean), d["N_mean"])
            self.assertLess(mean, F(633, 1000))
        for z in self.r["spectrum"]["far"]:
            i = z["input_indices"][0]
            u = tuple(z["colours"]), (z["lower"], z["external"])
            self.assertEqual(self.m.work(self.x[i]), self.m.work(u))
            self.assertEqual(a.radius(self.D, u), 4)

    def test_three_triples(self):
        s = self.r["spectrum"]
        self.assertEqual(s["by_clearance"], [[1, 727], [2, 82], [4, 1]])
        self.assertEqual(len(s["far"]), 1)
        y = s["far"][0]
        self.assertEqual(y["input_indices"], [461])
        self.assertEqual(y["upper_placements"], 1)
        self.assertIn(1, y["colours"])
        self.assertGreater(min(self.D[1, list(set(y["colours"]) - {1})]), 2)
        for duty, limit in [(2, 77), (1, 346)]:
            self.assertLess(a.c.weight(duty)[a.c.KEYS[461]], F(limit, 10**15))
        # A two-contact control can be reached by quiet-charge exchanges only.
        z, b = self.x[108]
        self.assertEqual(b, (7, 38))
        target = [(9, 11, 8), (36, 39, 37), (57, 77, 38)]
        self.assertEqual(set(z), {v for x, y, _ in target for v in (x, y)})
        self.assertTrue(all(nx.is_connected(self.g.subgraph(row)) for row in target))
        self.assertTrue(nx.is_connected(self.g.subgraph(sum(target, ()))))
        self.assertEqual(min(self.D[7, list(sum(target, ()))]), 2)
        self.assertEqual(
            [i for i, v in enumerate(a.c.word(a.c.KEYS[108], 0)) if v == 4], [4, 10]
        )
        self.assertEqual(a.c.PATH[4], 10)
        self.assertEqual(a.c.PROBE, 78)
        self.assertTrue(self.g.has_edge(78, 37))
        self.assertTrue(
            nx.has_path(
                self.g.subgraph(set(self.g) - set(z) - set(b) - {78, 37}), 10, 8
            )
        )
