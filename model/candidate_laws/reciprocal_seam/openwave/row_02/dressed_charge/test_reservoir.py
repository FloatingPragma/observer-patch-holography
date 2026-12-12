"""Reconstruct the twelve arm energies from one graph and independent mode kicks."""

from fractions import Fraction as F
from itertools import pairwise
import json
import unittest

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import conjugate as c, reservoir as r


class ReservoirTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(r.RECEIPT.read_bytes())

    def test_graph_energies(self):
        for key in ("outer", "inner", "moved"):
            table = self.data[key]
            tree = table["tree"]
            edges = list(map(tuple, self.data["chart_edges"])) + list(pairwise(tree))
            sites = sorted(set(sum(edges, ())))
            self.assertEqual(len(sites), 19)
            d = sp.zeros(len(sites), len(edges))
            for k, (a, b) in enumerate(edges):
                d[sites.index(a), k], d[sites.index(b), k] = 1, -1
            # Ground the Laplacian with a uniform projector. No split into
            # active and supplier degrees is used in the solve.
            inv = (d*d.T + sp.ones(len(sites))/len(sites)).inv()
            fields = {}
            for name, result in table["arms"].items():
                labels = c.COLOURS | dict(zip(c.ACTIVE, result["active"], strict=True))
                labels.update(zip(tree[1:], result["supplier"], strict=True))
                charge = sp.Matrix([CHARGE_THIRDS[labels.get(x, 0)] for x in sites])
                self.assertEqual(sum(charge), 0)
                self.assertEqual(sum(x == -3 for x in charge), 3)
                self.assertEqual(sum(x == 1 for x in charge), 9)
                e = d.T * inv * charge
                self.assertEqual(d * sp.Matrix(result["terminal_field_thirds"]), charge)
                self.assertEqual(sum(x*x for x in e[16:, :])/36, F(result["supplier_electric"]))
                self.assertEqual(sum(x*x for x in e[:16, :])/36, F(result["chart_electric"]))
                signs = result["active"]
                material = F((signs[0] != signs[1]) + (signs[2] != signs[3]), 2)
                self.assertEqual(F(e.dot(e)/36)+material, F(result["static_total"]))
                fields[name] = e[:16, :]
            a, b = [fields[name]-fields["reference"] for name in ("negative", "positive")]
            self.assertEqual(a+b, fields["both"]-fields["reference"])
            self.assertEqual(a.dot(b)/18, F(table["chart_changes"]["interaction"]))

    def test_displaced_field(self):
        device = c.Device()
        cmat = np.array(device.c, dtype=float)
        lam, u = np.linalg.eigh(cmat.T @ cmat)
        theta = 2*np.arcsin(np.sqrt(lam)/6)
        omega = 3*np.sin(theta)
        kick = cmat @ u / np.sqrt(36*lam*omega)
        for key in ("outer", "inner", "moved"):
            table = self.data[key]
            tree = tuple(table["tree"])
            blocks = r.schedule(tree, table["supplier_distances"])
            for arm, (negative, positive) in r.ARMS.items():
                row = table["arms"][arm]
                labels = dict(c.COLOURS) | dict(zip(c.ACTIVE, c.REFERENCE))
                labels.update(zip(tree[1:], table["arms"]["reference"]["supplier"]))
                alpha = np.zeros(3, dtype=complex)
                shifts = []
                for block, active in zip(blocks, (negative, positive, negative), strict=True):
                    for i, j in block:
                        x, y = labels.get(i, 0), labels.get(j, 0)
                        change = (CHARGE_THIRDS[y]-CHARGE_THIRDS[x]) if active else 0
                        shifts.append(change)
                        if active:
                            labels[i], labels[j] = y, x
                        edge = tuple(sorted((i, j)))
                        if edge in device.edges:
                            alpha += (change if i < j else -change)*kick[device.edges.index(edge)]
                        alpha *= np.exp(-1j*theta)
                self.assertEqual(shifts, row["writes_thirds"])
                self.assertEqual(row["active"], [labels[x] for x in c.ACTIVE])
                self.assertEqual(row["supplier"], [labels[x] for x in tree[1:]])
                self.assertAlmostEqual(abs(alpha)**2 @ omega, float(F(row["radiation"])), places=12)

    def test_supplier_and_attachment_controls(self):
        outer, inner, moved = [self.data[k] for k in ("outer", "inner", "moved")]
        self.assertEqual(outer["supplier_linear_cost"], "0")
        self.assertEqual(inner["supplier_linear_cost"], "1/6")
        self.assertEqual(outer["chart_changes"], inner["chart_changes"])
        self.assertNotEqual(outer["static_changes"], inner["static_changes"])
        self.assertEqual(outer["chart_changes"]["negative"], "-71/816")
        self.assertEqual(moved["chart_changes"]["negative"], "5/68")
        for case in (outer, inner, moved):
            branches = case["arms"]
            self.assertEqual(branches["both"]["supplier"], branches["reference"]["supplier"])
            self.assertEqual(case["chart_changes"]["both"], "-15/34")
            self.assertEqual(case["chart_half_exchange"]["both"], "1/17")

    def test_replay(self):
        self.assertEqual(r.report(), self.data)
