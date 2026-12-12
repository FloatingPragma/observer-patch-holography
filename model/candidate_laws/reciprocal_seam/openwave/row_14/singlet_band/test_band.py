"""Raw motion, source and signed control checks independent of diagonalization."""

from itertools import combinations
import json
import unittest
from . import measure as M
from ...row_13.fragment_threshold import joint
import numpy as np


class Band(unittest.TestCase):
    def test_rigid(self):
        # The eight occupied sites move successively into the vacancy one
        # position ahead. At zero exterior prefix the entire flux rotates too.
        for vacant_at in range(10):
            for lower in combinations(range(8), 2):
                begin = np.roll(
                    np.array([5 if k in lower else 1 for k in range(8)] + [0, 0]),
                    vacant_at,
                )
                initial = np.roll(np.cumsum(M.Q[np.roll(begin, -vacant_at)]), vacant_at)
                moved = begin.copy()
                field = initial.copy()
                for i in reversed(range(8)):
                    j = (i + vacant_at) % 10
                    k = (j + 1) % 10
                    op = M.swap_term(moved[j], moved[k], field[j])
                    moved[j], moved[k], field[j] = op.left, op.right, op.flux
                np.testing.assert_array_equal(moved, np.roll(begin, 1))
                np.testing.assert_array_equal(field, np.roll(initial, 1))

    def test_control(self):
        cases = [
            ([1, 1, 1, 1, 1, 1, 5, 5, 0, 0], None),
            ([5, 1, 1, 1, 1, 1, 1, 5, 0, 0], 1),
            ([1, 1, 1, 5, 5, 1, 1, 1, 0, 0], -1),
            ([0] * 10, 0),
        ]
        for w, sign in cases:
            for direction in [1, -1]:
                for delta in range(10):
                    x = (delta + direction * M.X) % 10
                    phase = np.exp(1j * M.PITCH * x)
                    q = np.array(M.CHARGE_THIRDS)[w] / 3
                    f = q @ phase
                    d = np.exp(1j * M.PITCH * (delta + direction * 3.5))
                    inferred = (abs(d + f) ** 2 - abs(d - f) ** 2) / 4
                    self.assertAlmostEqual(
                        inferred, np.dot(q, np.cos(M.PITCH * (M.X - 3.5)))
                    )
                    if sign is not None:
                        self.assertEqual(int(np.sign(inferred)), sign)

    def test_joint_tag_does_not_set_inner_sign(self):
        accepted = {}
        for pair in combinations(range(8), 2):
            labels = tuple(5 if j in pair else 1 for j in range(8)) + (0, 0)
            if joint.association(labels, 2):
                accepted[pair] = sum(M.CHARGE_THIRDS[x] for x in labels[3:5])
        self.assertEqual(len(accepted), 6)
        self.assertEqual((accepted[0, 7], accepted[3, 4]), (2, -6))
        for pairing in [(0, 7), (3, 4)]:
            self.assertIn(pairing, accepted)

    def test_joint_translation(self):
        r = json.loads((M.HERE / "transfer.json").read_bytes())
        for row in r["bins"]:
            self.assertLess(row["shells"][0], -1)
            self.assertAlmostEqual(sum(row["shells"]), 0, places=7)
            self.assertGreater(row["probability"], 0.0148)
        for j, row in enumerate(r["panels"]):
            self.assertEqual(int(np.argmax(row["joint"])), j)
            self.assertAlmostEqual(sum(row["joint"]) + row["other"], 1, places=7)

    def test_gap(self):
        # Each disconnected placement has four broken contacts. The
        # incidence matrix between compact and split has norm <=2.
        neighbours = {}
        for vacant in combinations(range(10), 2):
            p = np.ones(10, dtype=int)
            p[list(vacant)] = 0
            cuts = np.flatnonzero(p != np.roll(p, -1))
            left = len(cuts) == 2
            self.assertEqual(len(cuts), 2 if left else 4)
            destinations = []
            for j in cuts:
                v = p.copy()
                k = (j + 1) % 10
                v[j], v[k] = v[k], v[j]
                related = np.count_nonzero(v != np.roll(v, -1)) == 2
                if left:
                    self.assertFalse(related)
                if left != related:
                    destinations.append(tuple(np.where(v == 0)[0]))
            self.assertLessEqual(len(destinations), 2)
            neighbours[vacant] = destinations
        for a, row in neighbours.items():
            for b in row:
                self.assertIn(a, neighbours[b])

    def test_receipt(self):
        r = json.loads(M.OUT.read_bytes())
        h = r["observations"]["probes"]
        self.assertGreater(h[1]["gain_nanounits"], h[2]["gain_nanounits"])
        self.assertLess(h[1]["signed_ratio"], 0)
        self.assertGreater(h[2]["signed_ratio"], 0)
        for v in h:
            self.assertGreater(v["conditional_hit"], 0.98)
            self.assertAlmostEqual(
                (v["plus_x25"] - v["minus_x25"]) / (4 * v["phase_hit"]),
                v["signed_ratio"],
                places=7,
            )
        for j, row in enumerate(r["terminal"]["panels"]):
            self.assertEqual(row["peak"], j)
            self.assertAlmostEqual(sum(row["compact"]) + row["miss"], 1, places=7)
