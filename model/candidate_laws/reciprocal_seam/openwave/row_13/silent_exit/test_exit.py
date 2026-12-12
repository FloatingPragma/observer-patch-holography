"""Independent field recurrence, material labels and direct Collider contrasts."""

import json
import subprocess
import unittest
from fractions import Fraction as F
from hashlib import sha256

import networkx as nx
import numpy as np

from ..coherent_exit.overlap.pairs import chart
from ..coherent_exit.support import source
from ..local_response.replay import ENGINE, EXPECTED, GRID, HERE
from .check import RAW


class Exit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = json.loads(RAW.read_bytes())
        cls.source, cls.g = source()
        cls.seams = sorted(cls.g.edges)
        C, k = chart(cls.g)
        C = C.astype(float)
        H = (C * (6 / np.array(k))) @ C.T
        w, V = np.linalg.eigh(H)
        w[:79] = 0
        cls.kernels = {
            s: (V * np.cos(s * np.arccos(1 - w / 18))) @ V.T for s in (0, 241, 5202)
        }
        cls.D = np.array(
            [[int(a == v) - int(b == v) for a, b in cls.seams] for v in cls.g]
        )
        cls.unit = cls.d["scale"]

    def test_prices(self):
        for name in ["neutral", "positive"]:
            block = self.d[name]
            self.assertEqual(
                sorted(block["no_upper"] + [x["j"] for x in block["rows"]]),
                list(range(81)),
            )
            for row in block["rows"]:
                if "pulses" not in row:
                    continue
                q = self.source[name]["rows"][row["j"]]["q"]
                slots = block["sites"][:]
                charge = np.zeros(80)
                charge[slots] = q
                gradient = np.linalg.lstsq(self.D, charge, rcond=None)[0]
                u = np.zeros(105)
                v = np.zeros(105)
                for i, (a, b, d) in enumerate(row["pulses"]):
                    self.assertNotIn(slots[-1], [a, b])
                    self.assertEqual(charge[b] - charge[a], d)
                    charge[a], charge[b] = charge[b], charge[a]
                    slots = [a if x == b else b if x == a else x for x in slots]
                    (u if i < 2 else v)[self.seams.index((a, b))] += d
                    for n, K in self.kernels.items():
                        cost = (
                            np.linalg.norm(gradient + u) ** 2
                            - np.linalg.norm(gradient) ** 2
                            + v @ v
                            + 2 * v @ (gradient + K @ u)
                        ) / 18
                        lo, hi = row["prices"][str(n)][i]
                        self.assertLessEqual(lo / self.unit, cost)
                        self.assertLessEqual(cost, hi / self.unit)
                self.assertEqual(slots, row["end"])
                np.testing.assert_allclose(
                    self.D @ (gradient + u + v), charge, atol=1e-12
                )
                for edge, value in [((0, 16), -1), ((12, 16), 0), ((17, 19), -1)]:
                    self.assertAlmostEqual(
                        (gradient + u + v)[self.seams.index(edge)], value
                    )
                if row["result"] == "delivered":
                    last = row["prices"]["5202"][-1]
                    if row["j"] == 43:
                        self.assertLess(F(last[1], self.unit) + F(1, 18), 0)
                    if row["j"] == 52:
                        self.assertLess(
                            max(pair[1] for pair in row["prices"]["241"]), 0
                        )

    def test_barrier(self):
        row = next(x for x in self.d["positive"]["rows"] if x["result"] == "integer")
        self.assertEqual(row["j"], 63)
        self.assertEqual(
            [
                [nx.shortest_path_length(self.g, a, b) for b in [16, 19]]
                for a in [10, 36]
            ],
            [[5, 5], [6, 6]],
        )
        r = row["barrier"]
        limit = F(r["norm_before_upper"] + r["norm_after_upper"], self.unit)
        self.assertLess(limit**2, 11 - F(r["gradient_squared"]))

    def test_detector(self):
        det = self.d["detectors"]
        jobs = [
            dict(send=send, listen=listen)
            for i, j in [(0, 1), (1, 0), (1, 2), (2, 1)]
            for send in det["send"][i]
            for listen in det["listen"][j]
        ]
        self.assertEqual(len(jobs), 34)
        for a, b in det["listen"][1]:
            copy = self.g.copy()
            copy.remove_edge(a, b)
            self.assertFalse(nx.has_path(copy, a, b))
        jobs.extend(
            [dict(send=[6, 9], listen=[37, 78]), dict(send=[12, 16], listen=[12, 16])]
        )
        self.assertEqual(sha256(ENGINE.read_bytes()).hexdigest(), EXPECTED)
        payload = json.dumps(dict(width=2, times=3, jobs=jobs)).encode()
        out = json.loads(
            subprocess.check_output(
                ["node", HERE / "listen.mjs", ENGINE], input=payload
            )
        )
        self.assertEqual(sorted(out["edges"]), [list(e) for e in self.seams])
        for reading in out["reads"][:-2]:
            self.assertEqual(reading["opening"], [0] * 4)
            self.assertEqual(reading["weighted"], 0)
        self.assertEqual(out["reads"][-2]["opening"][1], -2 * GRID // 15)
        self.assertEqual(out["reads"][-1]["opening"], [GRID] * 4)
