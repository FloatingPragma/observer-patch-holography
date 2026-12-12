"""Independent checks of the pulse, marker and inventory conditions."""

from fractions import Fraction as F
from itertools import product
import json
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_01.contrast_routing import compare as c, walks as w


class WalkTests(unittest.TestCase):
    def test_receipt(self):
        self.assertEqual(json.loads(json.dumps(w.study())),
                         json.loads((c.HERE / "walks.json").read_text()))

    def test_gap_with_both_orientations(self):
        for j in range(4):
            start, _ = c.birth((1, 2, 3), j)
            for name in ("direct", "around"):
                out = c.exchange(start, w.WORDS[name])
                signed = 3 if start.labels[10] == c.L else -3
                self.assertEqual(w.shifts(start, out, w.PRE), [signed, -signed])
                self.assertTrue(all(out.labels[i] == start.labels[i]
                                    for i in range(c.N) if i not in (10, 11)))
            self.assertEqual(len(w.WORDS["around"]), 17)
            self.assertEqual(len(w.WORDS["singles"]), 7)

    def test_transient_fraction_in_a_fixed_load_walk(self):
        for j in range(4):
            start, _ = c.birth((1, 2, 3), j)
            here = start
            changes = set()
            for edge in w.WORDS["singles"]:
                here = c.exchange(here, (edge,))
                self.assertTrue(all(here.labels[i] in (1, 2, 3, 4, 5)
                                    for i in w.PATHS["singles"]))
                changes.add(abs(w.shifts(start, here, [(6,)])[0]))
            self.assertTrue(changes & {1, 4})
            self.assertEqual(w.shifts(start, here, [(6,), (7,), (9,)]), [0, 0, 0])

    def test_every_cut_on_the_occupied_sites(self):
        # Compare the pre-birth opening against the strict output followed
        # by each completed word. The three other sites along the long route
        # recover their vacancies, so their inclusion changes no final sum.
        start = w.opening((1, 2, 3))
        for j in (0, 1):
            initial, _ = c.birth((1, 2, 3), j)
            for edges in w.WORDS.values():
                out = c.exchange(initial, edges)
                a, b = start.field(), out.field()
                site = {i: b.enclosed([i])-a.enclosed([i]) for i in c.SITES}
                for pick in product((False, True), repeat=len(c.SITES)):
                    r = [i for i, mark in zip(c.SITES, pick, strict=True) if mark]
                    dw, dn, dc = c.subtract(w.inventory(out.labels, r), w.inventory(start.labels, r))
                    if dw == dc == 0:
                        self.assertEqual(sum(site[i] for i in r), -3*dn)

    def test_strict_changes_double_and_vacancy(self):
        start = w.opening((1, 2, 3))
        w0, _ = c.birth((1, 2, 3), 0)
        out = c.exchange(w0, w.TURN)
        self.assertEqual(start.labels[10:12], (c.D, c.V))
        self.assertEqual(out.labels[10:12], (c.U, c.U))
        self.assertEqual(w.compare(start, out, w.POST),
                         {"delta_W_N_C": [(0, -1, 0), (0, 1, 0)], "change_thirds": [3, -3]})
        quarter = w.changed(1, F(1, 4))
        self.assertEqual((quarter["gap"], quarter["strict_10_11"]), ("6", ["3", "-3"]))

    def test_half_gap_requires_the_changed_reading(self):
        for branch in range(4):
            for k in range(-3, 16):
                control = w.changed(branch, F(k, 12))
                self.assertEqual(control["equal_nonzero_halves"], k == 1 and branch % 2 == 1)
        self.assertEqual(w.changed(1, F(1, 12))["crossing_A_B_P"], ["-5", "-5", "10"])
        self.assertEqual(w.changed(1, F(0))["crossing_A_B_P"], ["-8", "-4", "12"])


if __name__ == "__main__":
    unittest.main()
