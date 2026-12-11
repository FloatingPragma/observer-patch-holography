"""Independently assemble the alternating charges and verify every cut witness."""

from fractions import Fraction
from itertools import accumulate, product
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import medium_bounds as mb


def cuts(word):
    # Positive sign toward the centre. The leftmost stock is nearest to it.
    charges = [colour-3*n for colour, n in zip((1, 2)*(len(word)//2), word, strict=True)]
    return [sum(charges[j:]) for j in range(1, len(word))]


class MediumBoundsTest(unittest.TestCase):
    def test_all_eight_site_words(self):
        for sign, gain in product((-1, 0, 1), (1, .5)):
            words = [w for w in product((1, 0), repeat=8) if sum(w) == 4+sign]
            lookup = {word: i for i, word in enumerate(words)}
            natural = np.diag([100*sum(q*q for q in cuts(w)) for w in words])
            for i, w in enumerate(words):
                for j in range(7):
                    moved = w[:j]+(w[j+1], w[j])+w[j+2:]
                    natural[i, i] += int(1800*gain)
                    natural[i, lookup[moved]] -= int(1800*gain)
            diag, rate, rows = mb._matrix(8, sign, gain, 0)
            actual = np.diag(diag)
            for i, row in enumerate(rows):
                for k in row:
                    actual[i, k] -= rate
            np.testing.assert_array_equal(actual, natural)
            self.assert_encloses(mb.bounds(8, sign, gain), np.linalg.eigvalsh(natural)[0]/3600)

    def assert_encloses(self, interval, value):
        lo, hi = interval
        self.assertIsInstance(lo, Fraction)
        self.assertIsInstance(hi, Fraction)
        self.assertTrue(lo <= value <= hi)
        self.assertLessEqual(hi-lo, Fraction(2, 10**11))

    def test_two_cut_count_and_perturbation(self):
        for sign in (0, 1):
            words = [w for w in product((1, 0), repeat=12) if sum(w) == 6+sign]
            base, rate, rows = mb._matrix(12, sign, 1, 0)
            for delta in (-1, 1):
                diag, new_rate, new_rows = mb._matrix(12, sign, 1, delta)
                self.assertEqual((rate, rows), (new_rate, new_rows))
                for w, a, b in zip(words, base, diag, strict=True):
                    field = cuts(w)
                    count = mb.block_count(field[2], field[6])
                    self.assertEqual(count, sum(w[3:7]))
                    self.assertEqual(b-a, delta*count)
            for delta in (-1, 0, 1):
                lo, hi = mb._enclose(12, sign, 1, delta)
                self.assertLessEqual(hi-lo, Fraction(2, 10**11))
        with self.assertRaises(ValueError):
            mb.block_count(0, 1)
        with self.assertRaises(ValueError):
            mb.block_count(0, 9)

    def test_polarization(self):
        ground = mb.mean_block_count(0)
        charged = mb.mean_block_count(1)
        self.assertTrue(2.013 < ground[0] <= ground[1] < 2.014)
        self.assertTrue(1.872 < charged[0] <= charged[1] < 1.874)
        lo, hi = mb.polarization_bounds()
        self.assertEqual((lo, hi), (charged[0]-ground[1], charged[1]-ground[0]))
        self.assertTrue(Fraction("-0.140914") < lo <= hi < Fraction("-0.139743"))

    def test_filling_and_gain(self):
        for gain, add, remove in ((1, .00253719, .05981155), (.5, -.01573753, .04196939)):
            a, b = mb.bounds(12, 0, gain)
            for sign, expected in ((1, add), (-1, remove)):
                x, y = mb.bounds(12, sign, gain)
                self.assertTrue(expected-1e-8 < x-b <= y-a < expected+1e-8)
        x, y = mb.bounds(16, 1, 1)
        a, b = mb.bounds(16, 0, 1)
        self.assertTrue(.00268268 < x-b <= y-a < .00268269)

    def test_endpoint_involution_on_every_word(self):
        # Reverse and complement all occupations, including the endpoints.
        # Derive the diagonal from near-to-far prefix sums on the whole line.
        for m in (8, 12, 16):
            sectors = {k: [] for k in (-1, 0, 1)}
            for w in product((1, 0), repeat=m):
                sign = sum(w)-m//2
                if sign in sectors:
                    sectors[sign].append(w)
            for d, t in product((0, 1), repeat=2):
                sign = 1-d-t
                left, rate, rows = mb._matrix(m, sign, 1, 0, t)
                right, other, dual = mb._matrix(m, -sign, 1, 0, 1-d)
                self.assertEqual(rate, other)
                rank = {w: i for i, w in enumerate(sectors[-sign])}
                perm = [rank[tuple(1-x for x in reversed(w))] for w in sectors[sign]]
                for i, w in enumerate(sectors[sign]):
                    q = [3*(1-d), *(1+j%2-3*x for j, x in enumerate(w)), -3*t]
                    self.assertEqual(sum(q), 0)
                    field = list(accumulate(q[:-1]))
                    self.assertEqual(field[0], 3*(1-d))
                    self.assertEqual(field[-1], 3*t)
                    energy = 100*sum(v*v for v in field[1:-1])
                    self.assertEqual(left[i], energy+rate*len(rows[i]))
                    self.assertEqual(left[i], right[perm[i]])
                    self.assertEqual(sorted(perm[j] for j in rows[i]), sorted(dual[perm[i]]))

    def test_separate_supplier_certificates(self):
        for m, charges in ((8, (-.0153649468, -.00279463894)),
                           (12, (.00152770271, .00006934409)),
                           (16, (-.00014415043, .00000306166))):
            for gain, expected in zip((1, .5), charges, strict=True):
                base = mb.endpoint_bounds(m, 1, 0, gain)
                first = mb.endpoint_bounds(m, 0, 0, gain)
                second = mb.endpoint_bounds(m, 1, 1, gain)
                both = mb.endpoint_bounds(m, 0, 1, gain)
                self.assertEqual(base, mb.bounds(m, 0, gain))
                self.assertEqual(first, tuple(x+Fraction(1, 4) for x in mb.bounds(m, 1, gain)))
                self.assertTrue(max(first[0], second[0]) <= min(first[1], second[1]))
                self.assertTrue(base[1] < first[0] and first[1] < both[0])
                lo, hi = mb.interaction_bounds(m, gain)
                self.assertTrue(expected-1e-10 < lo <= hi < expected+1e-10)
                self.assertLessEqual(hi-lo, Fraction(8, 10**11))
                self.assertGreater(lo*hi, 0)

    def test_invalid_settings(self):
        for m, sign, gain in ((7, 0, 1), (12, 2, 1), (12, 0, 0)):
            with self.assertRaises(ValueError):
                mb.bounds(m, sign, gain)
        for d, t in ((2, 0), (0, -1), (-1, 1)):
            with self.assertRaises(ValueError):
                mb.endpoint_bounds(8, d, t, 1)


if __name__ == "__main__":
    unittest.main()
