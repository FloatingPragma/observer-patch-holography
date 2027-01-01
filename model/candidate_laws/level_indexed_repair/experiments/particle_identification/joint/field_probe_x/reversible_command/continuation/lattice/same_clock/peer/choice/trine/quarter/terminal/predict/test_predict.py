"""Regression tests for the prediction, its premises, and both negative controls."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import unittest

REPLAY = run_path(str(Path(__file__).with_name("read.py")))
PREDICT = REPLAY["predict"]


class TerminalPrediction(unittest.TestCase):
    def test_book_replay_including_both_controls(self):
        results = REPLAY["check"]()
        self.assertEqual(len(results), 3)
        for _, _, forecast in results:
            self.assertEqual(forecast, (F(1, 64), F(15, 64)))

    def test_calibration_and_missing_premises(self):
        half = F(1, 2)
        rows = {
            0: (1, -half, -half),
            2: (-half, -half, F(1, 4)),
            7: (-half, F(1, 4), -half),
            "T": (F(1, 4), F(1, 4), F(5, 8)),
        }
        self.assertEqual(PREDICT(rows, (half, 0)), (F(1, 32), F(15, 32)))
        with self.assertRaises(AssertionError):
            PREDICT(rows, (half, F(1, 64)))
        # A reversed pole order exchanges the two predictions.
        opposite = rows | {"T": tuple(-x for x in rows["T"])}
        self.assertEqual(PREDICT(opposite, (half, 0)), (F(15, 32), F(1, 32)))
        # A preparation in just one plane cannot establish anticommutation.
        with self.assertRaises(AssertionError):
            PREDICT(rows | {"T": rows[2]}, (half, 0))


if __name__ == "__main__":
    unittest.main()
