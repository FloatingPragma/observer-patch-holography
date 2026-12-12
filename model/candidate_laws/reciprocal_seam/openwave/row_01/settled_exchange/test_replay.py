"""Check the deployment and the scope of the electric unit."""
import json
from fractions import Fraction as F
from itertools import product
import unittest

from . import replay as r


class Comparison(unittest.TestCase):
    def test_native(self):
        data = json.loads((r.HERE / 'readings.json').read_text())
        self.assertEqual(r.measure(data['schedule']), data)
        for shot in data['trials']:
            self.assertEqual(shot['settled'][4:], [-3, -3])
            self.assertEqual(shot['checks'], 96)
            if shot['shift']:
                self.assertEqual(sorted(shot['compared'][4:]), [-6, 0])
            else:
                self.assertEqual(shot['settled'], shot['compared'])

    def test_index_and_counterexample(self):
        for c, w, k in product(range(-5, 6), repeat=3):
            delta = 2*c-3*w
            # g=1. Every nonzero material index admits a half in this family.
            if delta:
                colour = F(1-2*k+w, delta)
                if not colour:
                    colour = F(-1-2*k+w, delta)
                u = (-3*colour-1)/2
                self.assertNotEqual(colour, 0)
                self.assertEqual(abs(colour*c + u*w + k), F(1, 2))
            else:
                for colour in [F(1, 5), F(3), F(-1, 4)]:
                    u = (-3*colour-1)/2
                    self.assertEqual(colour*c + u*w + k, k-c//3)

    def test_parity_is_not_raw_charge(self):
        result = r.residual()
        self.assertEqual(result['per_load'], '-3/2')
        for s in result['records']:
            self.assertIn(0, s['raw'])
            self.assertEqual(len(set(s['adjusted'])), 1)
            self.assertEqual(sum(s['raw']), sum(map(F, s['adjusted'])))
        opposite = r.controls()['opposite']
        self.assertEqual(opposite['parent'], '0')
        self.assertEqual(opposite['frozen'][0], ['-1', '-1'])
        self.assertEqual(r.controls()['equal']['gap'], '0')
