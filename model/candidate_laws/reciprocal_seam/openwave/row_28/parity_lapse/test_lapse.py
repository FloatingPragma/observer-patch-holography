"""Exact arithmetic controls for the static inversion and checks on the receipt."""

from fractions import Fraction as F
import json
import unittest

from .measure import HERE, invert, run


def control(r, lam, step, x):
    # Squared local readings with deliberately unequal gains, ambient mass
    # length 1/100, and source-dependent common transfer interval.
    y = [
        g**2 * (1 - 2 * (F(1, 100) + x * step) / s - lam * s**2) * (x + 2) ** 2
        for s, g in zip(r, [4, 11, 5])
    ]
    return [a / y[0] for a in y[1:]]


class TestClocks(unittest.TestCase):
    def test_invert_and_predict(self):
        r = [1, 2, 3]
        for lam in (F(0), F(1, 100), F(-1, 100), F(1, 13)):
            for step in [F(1, 200), F(-1, 400), F(1, 10**12)]:
                records = [control(r, lam, step, x) for x in range(4)]
                ratios = list(zip(*records[:3]))
                got, held = invert(r, ratios)
                self.assertEqual(got, lam)
                self.assertEqual(held, records[3])
                self.assertEqual(invert([5 * s for s in r], ratios), (lam / 25, held))
                if lam == F(1, 13):
                    self.assertEqual(len(set(ratios[1])), 1)

    def test_reject(self):
        r = [1, 2, 3]
        with self.assertRaisesRegex(ValueError, "flat"):
            invert(r, [[1, 1, 1], [3, 3, 3]])
        with self.assertRaisesRegex(ValueError, "linear"):
            invert(r, [[1, 2, 3], [3, 3, 3]])
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            invert(r, [[1, 2, 4], [1, 2, 5]])
        with self.assertRaisesRegex(ValueError, "ordered"):
            invert([1, 2, 2], [[1, 1, 1], [3, 3, 3]])

    def test_replay(self):
        d = run()
        self.assertEqual(d, json.loads((HERE / "readings.json").read_bytes()))
        self.assertEqual([s["work"] for s in d["stationary_source"]], [16, 17, 17, 18])
        self.assertEqual([s["face"] for s in d["receivers"]], [4, 4, 14, 14, 9, 9])
        for s in d["receivers"]:
            slopes = s["electric_shifts_rad"]
            self.assertLess(abs(sum(slopes)), 3.1e-6)
            self.assertGreater(min(map(abs, slopes)), 0.16)
            self.assertGreater(s["common_control_rad"], 90e-6)
