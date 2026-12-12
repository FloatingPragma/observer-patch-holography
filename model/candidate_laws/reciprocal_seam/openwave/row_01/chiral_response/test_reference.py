import json
import unittest
from fractions import Fraction as F

from . import reference as ref


class ReferenceTest(unittest.TestCase):
    def test_replay(self):
        data = ref.study()
        self.assertEqual(data, json.loads((ref.HERE / 'reference.json').read_text()))
        self.assertEqual(len(data['trials']), 4)
        self.assertEqual(data['term_counts'], [55, 49, 102])
        for label, expected in [('registered', F(3, 4)), ('quarter', F(1, 2)), ('half', F(1, 2))]:
            arms = [t['rules'][label] for t in data['trials']]
            self.assertEqual(sum(F(a['returned'][1]) for a in arms)/4, expected)
            self.assertTrue(all(a['local_visibility'] == 0 for a in arms))

    def test_eraser(self):
        self.assertEqual(ref.erasers(1), ['1/2', '0', '0', '1/2'])
        self.assertEqual(ref.erasers(0), ['1/4']*4)
