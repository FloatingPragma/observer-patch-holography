"""Checks on the entire amplitudes, occupied sectors and signed observer records."""

import json
import unittest
from fractions import Fraction as F

from model.candidate_laws.reciprocal_seam.openwave.row_01.contrast_routing import compare as c


class RoutingTests(unittest.TestCase):
    def test_receipt(self):
        self.assertEqual(json.loads(json.dumps(c.study())),
                         json.loads((c.HERE / "result.json").read_text()))

    def test_basis_and_signs(self):
        # An independent expansion of the two projectors on each incident word.
        for j in range(4):
            arm = c.initial(j)
            self.assertEqual(set(arm.values()), {-1, 1})
            for w in arm:
                at_11 = w.labels[11]
                self.assertEqual({at_11, w.labels[10]}, {c.L, c.U})
                self.assertEqual(w.labels[8], c.U)
                s, t = c.route(w, c.S), c.route(w, c.T)
                st = c.route(t, c.S)
                self.assertEqual(st, c.route(s, c.T))
                out = c.apply({w: F(1)}, c.controlled(c.T))
                if at_11 == c.L:
                    self.assertEqual(len({w, s, t, st}), 4)
                    self.assertEqual(out, {w: F(1, 2), s: F(1, 2),
                                           t: F(1, 2), st: F(-1, 2)})
                else:
                    self.assertEqual(s, w)
                    self.assertEqual(out, {w: 1})

    def test_deficits_and_tag(self):
        for target, change in ((c.B, (-2, -1, 0)), (c.C, (-2, 0, -1)),
                               (c.T, (-1, -1, -1))):
            reference, = c.arm_rows(1, target)
            self.assertEqual(reference["absolute"], (0, 1, 1, -3, 1))
            rows = c.arm_rows(0, target)
            self.assertEqual({(r["lower_at"], r["difference"][:3]) for r in rows},
                             {(a, b) for a in (8, 11) for b in ((-3, 0, 0), change)})
            for r in rows:
                self.assertEqual(r["conditional_probability"], "1/4")
                if r["difference"][:3] == (-1, -1, -1):
                    self.assertEqual(r["absolute"], (-1, 0, 0, 0, 1))
                    self.assertEqual(r["colour_difference"], (2, -1, -1, 0, 0))
                    self.assertEqual(r["currents"][1:], (1, 1))

    def test_actual_weak_delivery(self):
        # The same detector can report the lower product at either remote station.
        for edges, delta in zip(c.DELIVERIES, [(0, -3, 0), (0, 0, -3)], strict=True):
            a, b = [c.read(c.exchange(c.birth((1, 2, 3), j)[0], edges)) for j in (0, 1)]
            self.assertEqual((a[2], b[2]), (edges[-1][1], 10))
            self.assertEqual(a[1], b[1])
            self.assertEqual(c.subtract(a[0], b[0])[:3], delta)

    def test_missing_target_link(self):
        before, _ = c.birth((1, 2, 3), 0)
        moved = c.route(before, c.B)
        self.assertEqual(c.subtract(c.read(moved)[0], c.read(before)[0]), (1, -1, 0, 0, 0))
        # Transport the labels without the outward +1 and facing −1.
        with self.assertRaises(AssertionError):
            c.snapshot(moved.labels, before.field())

    def test_word_copy_destroys_routing_contrast(self):
        for j in (0, 1):
            for mark in (False, True):
                counts = c.outcomes(c.initial(j), c.controlled(c.T), marked=mark)
                p = sum(p for (_, ccounts, _), p in counts.items() if ccounts[0] == 2)
                self.assertEqual(p, F(1, 2) if mark or j == 0 else F(0))


if __name__ == "__main__":
    unittest.main()
