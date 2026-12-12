"""Cross-check readback, uncertainty, access and reuse on matched copies."""

from fractions import Fraction as F
import json
from math import sin

import numpy as np
import unittest

from . import measure as m


class ExchangeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = m.run()
        cls.r = cls.record["registered"]

    def test_replay(self):
        saved = json.loads((m.HERE / "readings.json").read_text())
        self.assertEqual(saved, json.loads(json.dumps(self.record)))
        self.assertEqual(self.r["endpoints"], (1597150784, 1597150787))

    def test_delay_and_orientation(self):
        samples = self.r["reciprocal_field_changes"]
        for side, current in enumerate([3, -3]):
            y = [F(row[side]) for row in samples]
            self.assertEqual(m.phase(y, current, 0), 0)
            self.assertEqual(m.phase(y, current, 1), F(-11, 324))
            y[2] = y[1]
            self.assertEqual(m.phase(y, current, 1), 0)
            with self.assertRaises(AssertionError):
                m.access([x * current / 3 for x in y])

    def test_carry_survival(self):
        f = F(206, 209)
        self.assertLess(f**320 + F(1, 5000), F(1, 100))
        self.assertLess(F(1, 100), f**318)
        self.assertGreater(abs(sin(11 / 324)), float(m.FLOOR))
        self.assertEqual(m.budget(m.FLOOR), 319)
        self.assertLess(m.budget(F(3394, 100000)), 320)

    def test_phase_loss_control(self):
        # One oscillator. Compare the first bright probability to the
        # exact vacuum overlap. Delaying one copy by half a turn
        # changes the sign test, a common delay leaves it intact.
        x = np.array([0.2j])
        z = m.detection(x, np.array([-1 + 0j]))
        self.assertAlmostEqual(
            z["first_dark_and_cumulative"][0][1], 0.5 * (1 - np.exp(-0.04))
        )
        self.assertAlmostEqual(
            z["first_dark_odd_with_skew"], 0.5 * (1 - np.exp(-0.04)), places=9
        )

    def test_receiver(self):
        for row in self.record["full_sphere_check"]["receivers"]:
            a, b = row["second_probe_xy"]
            self.assertAlmostEqual(a[1], -b[1])
            self.assertAlmostEqual(np.arctan2(a[1], a[0]), -float(F(row["angle"])))
            self.assertLess(row["first_dark_odd_with_skew"], 0.54)
            self.assertLess(row["marked_odd"], 0.5)

    def test_two_copies_and_durable_register(self):
        r = self.r["continuing_register"]
        k = r["retained_signs"]
        self.assertGreater(k * F(693, 1000), 2 * 20 * 4**202 * F("1.6309682414") / 4)
        self.assertLess(r["whole_message_failure_upper"], 0.0013)
        self.assertEqual(r["appointments"], k * 4 * r["pairs_per_sign"])
