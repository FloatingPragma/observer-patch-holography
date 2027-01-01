"""Check the prospective thresholds, same-prefix controls and held return."""
from pathlib import Path
from runpy import run_path
import unittest

E = run_path(str(Path(__file__).with_name("relay.py")))
R = E["R"]


class LocalPrice(unittest.TestCase):
    def test_forecasts(self):
        self.assertEqual(R["check"]()["cases"], 216)
        self.assertEqual(E["check"]()["pairs"], 16)

    def test_intervention_and_control(self):
        f = {"latestForeignCredit": 132}
        t = {"latestForeignCredit": 133}
        self.assertEqual(R["price"](f, t), 2)
        self.assertEqual(R["predict"](f, t, 1, 0, True), (7, 146))
        self.assertEqual(R["predict"](f, t, 1, 1, True), (33, 148))
        self.assertEqual(R["predict"](f, t, 1, 0, False), (33, 146))
        t["latestForeignCredit"] += 1
        self.assertEqual(R["price"](f, t), 1)
        self.assertEqual(R["predict"](f, t, 1, 0, True), (33, 148))
        self.assertEqual(R["predict"](f, t, 1, 1, True), (33, 149))

    def test_two_readings(self):
        side = run_path(str(Path(__file__).with_name("side_read.py")))
        self.assertEqual(side["check"](), {"total": 48, "added": 20, "decoded": 8})

    def test_invalid_chain(self):
        row = R["data"]()["3,3,0,0,0"]["25/1"]["arms"]["0/0/0"]
        with self.assertRaises(AssertionError):
            E["contact"](row, 75, 1, 54, 1, 1)


if __name__ == "__main__":
    unittest.main()
