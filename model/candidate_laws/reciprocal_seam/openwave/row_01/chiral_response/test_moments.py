import json
from fractions import Fraction as F
from itertools import permutations
import unittest

from . import measure as m


class ParityTests(unittest.TestCase):
    def test_records(self):
        d = json.loads((m.HERE / 'comparison.json').read_text())
        self.assertEqual(m.measure(), d)
        for row in d['measured']:
            self.assertEqual(row['moments_odd_minus_even'], ['0']*6)

    def test_power_and_mirror_controls(self):
        for t in [F(-7, 13), F(0), F(1, 4), F(1, 2), F(1), F(8, 3)]:
            q = [-3*t, -3*(1-t), 1, 1, 1]
            r = m.inspect(m.menu(q), -3)
            self.assertEqual(r['moments_odd_minus_even'][-1], str(1080*t*(1-t)))
            self.assertEqual(bool(m.mass_candidates(q)), t in (0, 1))
            self.assertTrue(m.mass_candidates(q, mirror=True))
            self.assertTrue(r['pooled_sign_symmetric'])

    def test_unequal_colours(self):
        for a, b, c in permutations([F(-1, 3), F(5, 6), F(5, 2)]):
            q = [F(-3, 8), F(-21, 8), a, b, c]
            self.assertFalse(m.inspect(m.menu(q), -3)['equal_lists'])
            self.assertTrue(m.inspect(m.menu([0, -3, a, b, c]), -3)['equal_lists'])

    def test_nonadditive_menu_fails(self):
        sums = m.menu([-3, 0, 1, 1, 1])
        sums[7] += 1
        with self.assertRaisesRegex(AssertionError, 'non-additive'):
            m.inspect(sums, -3)
