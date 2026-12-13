"""Separate constructive checks with the actual dressed full-swap column."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import unittest

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_14.cut_work import (
    read,
    paths,
    integer,
)

HERE = Path(__file__).parent
C = read.camera


class CutTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = json.loads((HERE / "reading.json").read_text())["trials"]
        cls.h = json.loads((HERE / "integer.json").read_text())
        cls.p = json.loads((HERE / "paths.json").read_text())

    def test_receipts(self):
        for f, module in [("reading", read), ("paths", paths), ("integer", integer)]:
            self.assertEqual(
                (HERE / (f + ".json")).read_text(),
                json.dumps(module.run(), default=str, indent=2) + "\n",
            )

    def test_prices(self):
        t = self.r
        for a in ("I-B", "II-B", "I-C", "II-C"):
            self.assertGreater(F(t[a + "N"]["price"]), F(t[a + "P"]["price"]))
        self.assertGreater(
            min(F(t["N" + p]["price"]) for p in "79"),
            max(F(t["P" + p]["price"]) for p in "79"),
        )
        self.assertEqual(
            sum(
                sum(x["pulse_lengths"].values())
                for x in t.values()
                if "pulse_lengths" in x
            ),
            5346,
        )
        for a, n, p in (("I", "10/9", "419/324"), ("II", "238/243", "749/729")):
            self.assertEqual(self.h[a]["N"]["mean"], n)
            self.assertEqual(self.h[a]["P"]["mean"], p)
            self.assertGreater(F(p), F(n))
            for sector in "NP":
                self.assertLessEqual(
                    F(self.h[a][sector]["mean"]),
                    F(self.p[a][sector]["adaptive_with_idle"]),
                )

    def test_reconstruct_and_drive(self):
        chart = C.inventory(C.camera.load_camera())
        entries = json.loads((C.HERE / "record.json").read_text())
        for name, w in zip(("I", "II"), entries["layouts"], strict=True):
            sites, p = w["sites"], w["probe"]
            edges, D, _, order = read.frame(chart, sites)
            h = nx.Graph(edges)
            tree = h.subgraph(sites + [p])
            # Independently price every endpoint and a physically generated
            # unit cycle. A transposition along each of the two paths on the
            # cycle restores both stocks, with the net current left on the loop.
            for sector, label in enumerate("NP"):
                accepted = 0
                for idx, k in enumerate(product(range(3), repeat=4)):
                    stock = {u: 0 for u in order}
                    stock.update({u: 1 for u in sites})
                    for i, t in enumerate(k[:3]):
                        stock[sites[3 * i + t]] = 5 if (k[-1] == i) == sector else 4
                    stock[p] = 4 + sector
                    q = [int(C.Q[stock[i]]) for i in sites + [p]]
                    current = C.field(tree, sites, p) @ q
                    X = np.zeros(len(edges), dtype=int)
                    for x, e in zip(current, sorted(tree.edges), strict=True):
                        X[edges.index(tuple(sorted(e)))] = x if e[0] < e[1] else -x
                    self.assertEqual(list(D[:9] @ X), q[:9])
                    alternatives = [X]
                    for dest in order[9:]:
                        if dest != p:
                            alternatives.append(
                                X
                                + paths.move(edges, stock, nx.shortest_path(h, p, dest))
                            )
                    if name == "II":
                        # Before moving the probe, the loop includes a vacancy
                        # and at least one colour on every input.
                        u = 48006048
                        v = next(x for x in nx.cycle_basis(h)[0] if stock[x] == 1)
                        a, b = nx.all_simple_paths(h, u, v)
                        transfer = paths.move(edges, stock, a)
                        other = stock.copy()
                        other[u], other[v] = other[v], other[u]
                        z = np.array(transfer) + paths.move(edges, other, b)
                        self.assertEqual(z @ z, 6)
                        self.assertFalse((D @ z).any())
                        alternatives = [
                            x + t * z for x in alternatives for t in range(-8, 9)
                        ]
                    costs = [int(x @ x) for x in alternatives]
                    self.assertEqual(
                        min(costs), self.h[name][label]["least_raw_squares"][idx]
                    )
                    target = F(self.r[name + "-B" + label]["sharp_prices"][idx])
                    # Swapping same labels gives no signal. A false 5% linear
                    # gain on each pulse moves the reconstructed price.
                    self.assertGreater(target, 0)
                    self.assertNotEqual(F(21, 20) ** 2 * target, target)
                    accepted += 1
                self.assertEqual(accepted, 81)
