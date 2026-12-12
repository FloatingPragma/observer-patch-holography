from fractions import Fraction as F
import json
import unittest

from . import faces


class SameFace(unittest.TestCase):
    def test_joint_replay(self):
        expected = json.loads((faces.act.HERE / "faces.json").read_bytes())
        self.assertEqual(expected, faces.compare())

    def test_other_hexagon(self):
        _, rows, cols, counts, _ = faces.act.geometry(None)
        self.assertEqual(counts[0], counts[2])
        with self.assertRaises(AssertionError):
            faces.identify(rows, rows, 0, cols[0], cols[2])

    def test_harmonic_not_arithmetic(self):
        x, y = F(1, 2), F(3)
        self.assertGreater(((x + y) / 2) ** 2, 3 * F(27, 28) ** 2)
        self.assertLess(faces.harmonic(x, y) ** 2, 3 * F(27, 28) ** 2)
        self.assertGreater(faces.harmonic(F(2), F(2)) ** 2, 3 * F(27, 28) ** 2)
