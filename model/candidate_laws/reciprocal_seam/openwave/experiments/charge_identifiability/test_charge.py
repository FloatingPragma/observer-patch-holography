"""Run at RER root with python3 -B -m unittest <package>.test_charge."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import unittest

from model.candidate_laws.reciprocal_seam.openwave.experiments.charge_identifiability import measure as m


class Check(unittest.TestCase):
    def test_material_support(self):
        # Compare with producer branches. No electric shifts enter the solver.
        from model.experiments.joined_seam.replay import charged_write
        from model.candidate_laws.reciprocal_seam import electric
        for a, b in product(range(7), repeat=2):
            words = list(m.branches(a, b))
            repair = Counter(x for name, x in words if name == "repair")
            if {a, b} == {0, 6}:
                self.assertEqual(repair, Counter((x, y) for (_, _, x, y), amp
                                                 in charged_write(a, b).items() if amp != 0))
            self.assertEqual(repair, Counter((z.left, z.right)
                                             for z in electric.repair_terms(a, b)))
            swap = electric.swap_term(a, b)
            self.assertIn(("exchange", (swap.left, swap.right)), words)
            self.assertIn(("withhold", (a, b)), words)

    def test_independent_assignments(self):
        # Compare charge sums directly. Reversing weak labels also works
        # when the corresponding weak detector is reversed.
        for c, x in [(F(1, 3), 0), (F(37, 147), 0), (F(1, 3), F(1, 2)),
                     (F(181, 723), 0), (F(1, 3), 1)]:
            q = (0, c, c, c, -x, x-1, -1)
            for a, b in product(range(7), repeat=2):
                for _, (i, j) in m.branches(a, b):
                    self.assertEqual(q[a] + q[b], q[i] + q[j])
            self.assertEqual(q[4] == q[1]+q[2]+q[3]+q[5] == 0,
                             (c, x) == (F(1, 3), 0))
            self.assertEqual(q[5] == q[1]+q[2]+q[3]+q[4] == 0,
                             (c, x) == (F(1, 3), 1))
        self.assertNotEqual(m.counts((1, 2)), m.counts((4, 5)))
        self.assertEqual(m.residual((3, 0, 1), F(1, 6), F(1, 2)), 0)
        self.assertNotEqual(m.residual((0, 1, 0), F(1, 6), F(1, 2)), 0)

    def test_histogram_optimum(self):
        # Optimize over independent input and returned histograms and
        # absolute deviations. No candidate distribution enters this LP.
        from scipy.optimize import linprog
        for k, s in product(range(1, 8), (F(1), F(2, 3), F(1, 2))):
            n = k + 1
            rows = []
            for i in range(n):
                for sign in (1, -1):
                    row = [0]*(3*n)
                    row[i], row[n+i], row[2*n+i] = sign, -sign, -1
                    rows.append(row)
                row = [0]*(3*n)
                row[n+i] = float(s)
                if i < k:
                    row[i+1] = -1
                rows.append(row)
            result = linprog([0]*(2*n)+[.5]*n, A_ub=rows, b_ub=[0]*len(rows),
                             A_eq=[[1]*n+[0]*(2*n), [0]*n+[1]*n+[0]*n],
                             b_eq=[1, 1], method="highs")
            self.assertTrue(result.success)
            self.assertAlmostEqual(result.fun, float(m.bound(k, s)), places=9)
        with self.assertRaises(ValueError):
            m.bound(0, F(1))
        same = [F(1, 2)]*2
        self.assertEqual(m.variation(same, same), 0)
        self.assertTrue(m.bound(2, F(1, 2)) > 0)


if __name__ == "__main__":
    unittest.main()
