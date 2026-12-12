"""Tests for the one-time sign and conditional area comparison."""

import json
from math import log, sin
import unittest

if __package__:
    from . import check as m
else:
    import check as m


class TestRim(unittest.TestCase):
    def test_envelope(self):
        for i in range(-1000, 1001):
            x = i / 1000
            self.assertLessEqual(abs(x - 8 * sin(x) / 7), 0.05)

    def test_other_times(self):
        # The earlier spectral inversion used all three exposures. No
        # held-time estimate or energy shift enters check.py's bound.
        rows = m.run()["results"]
        source = m.archive()["results"]
        for name, record in rows.items():
            k = record["minimum_absolute_shift"]
            opening = source[name]
            if not k:
                self.assertEqual(name, "uniform")
                continue
            sign = 1 if record["shift_direction"] == "up" else -1
            self.assertGreater(min(sign * b for b in opening["internal_shift"]), k)
            if name.startswith("quiet_"):
                b = opening["hand_shift"]
                p = 0.4 + b / 5
                self.assertGreater(
                    log((1 - b) / (1 + b)), record["minimum_peak_joint_slope"]
                )
                self.assertGreater(
                    log((1 - p) / p) - log(1.5), record["minimum_peak_area_residual"]
                )

    def test_reversal(self):
        panel = m.archive()["results"]["quiet_short"]
        a = m.check(panel)
        v = panel["plus_counts"][0]
        v[1], v[2] = v[2], v[1]
        b = m.check(panel)
        self.assertEqual(a["minimum_absolute_shift"], b["minimum_absolute_shift"])
        self.assertEqual((a["shift_direction"], b["shift_direction"]), ("down", "up"))

    def test_repeat(self):
        self.assertEqual(m.run(), json.loads((m.HERE / "readings.json").read_text()))


if __name__ == "__main__":
    unittest.main()
