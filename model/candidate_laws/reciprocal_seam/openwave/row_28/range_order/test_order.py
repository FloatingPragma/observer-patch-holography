"""Independent integer propagation and checks on the saved observer words."""

from fractions import Fraction
from itertools import product
import json
from math import lcm
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_28.range_order import measure as m


class TestOrder(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((m.HERE / "record.json").read_text())
        cls.table = [
            {int(k): v for k, v in row.items()}
            for row in cls.receipt["forward_minus_parked_1e8"]
        ]

    def test_receipt(self):
        self.assertEqual(json.loads(json.dumps(m.run())), self.receipt)

    def test_electric_recurrence(self):
        # Eliminate the magnetic variable. Use an integer common
        # denominator at each order instead of the two staggered steps.
        _, edges, cols, corners, _ = m.ring.aperture()
        scale = lcm(*(3 * c for c in corners))
        for i, row in zip(m.CALLERS, self.table, strict=True):
            cur = {e: 3 * int(e == edges[i]) for e in edges}
            prev = cur.copy()
            for t in range(5):
                for j, trace in row.items():
                    q = Fraction(cur[edges[j]], scale**t)
                    self.assertEqual(round(q * 10**8), trace[t])
                nxt = {e: scale * (2 * cur[e] - prev[e]) for e in edges}
                for col, c in zip(cols, corners, strict=True):
                    value = sum(cur[e] * s for e, s in col.items()) * (
                        2 * scale // (3 * c)
                    )
                    for e, s in col.items():
                        nxt[e] -= s * value
                prev, cur = {e: scale * z for e, z in cur.items()}, nxt

    def test_every_group(self):
        outcomes = set()
        for a, b in self.receipt["partitions"].values():
            word = []
            for row in self.table:
                ta, tb = (
                    next((t for t, x in enumerate(row[j]) if x), 5) for j in (a, b)
                )
                self.assertNotEqual(ta, tb)
                winner = row[a if ta < tb else b]
                self.assertGreater(max(map(abs, winner[: max(ta, tb)])), 10001)
                word.append(ta < tb)
            outcomes.add(tuple(word))
            outcomes.add(tuple(not b for b in word))
        self.assertEqual(
            outcomes, {v for v in product((False, True), repeat=5) if len(set(v)) > 1}
        )

    def test_loss_of_resolution(self):
        self.assertEqual(len(m.splits(self.table, m.RESPONDERS, 100000, 100000)), 12)
        self.assertLess(max(self.receipt["delete_one"].values()), 15)
        self.assertFalse(m.splits(self.table[:1] * 5, m.RESPONDERS))

    def test_plane_control(self):
        normals = self.receipt["tetrahedron_control"]
        self.assertEqual(len(normals), 14)
        for i, vals in enumerate(normals, 1):
            self.assertEqual(4 * vals[-1], sum(vals[:-1]))
            self.assertLess(vals[-1], 0)
            self.assertEqual(sum(1 << j for j, x in enumerate(vals) if x > 0), i)
