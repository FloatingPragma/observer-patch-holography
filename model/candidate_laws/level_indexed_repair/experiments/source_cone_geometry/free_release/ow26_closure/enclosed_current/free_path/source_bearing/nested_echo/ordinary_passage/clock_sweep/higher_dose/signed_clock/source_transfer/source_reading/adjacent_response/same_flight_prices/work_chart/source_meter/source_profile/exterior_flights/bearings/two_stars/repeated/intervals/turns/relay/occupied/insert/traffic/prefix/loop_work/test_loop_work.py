"""Regress the measured readings and the work comparison, including the controls."""
from pathlib import Path
from runpy import run_path
import unittest

S = run_path(str(Path(__file__).with_name("slots.py")))
C, W = S["C"], S["C"]["W"]


class LoopWork(unittest.TestCase):
    def test_count_and_followups(self):
        self.assertEqual(C["check"](), (160, 16, 2))

    def test_slot_transfer(self):
        self.assertEqual(S["check"](), (576, 304232, 16))

    def test_work_bounds(self):
        self.assertEqual(W["check"](), ([9], [4], [4, 9], [666, 661, 689, 662, 666, 667, 665]))

    def test_future_certificate(self):
        future = run_path(str(Path(__file__).with_name("later.py")))
        a = W["prepare"](202, seed=1477)
        self.assertEqual(future["certificate"](a), 2177859503)

    def test_delayed_grant_changes_sign(self):
        for counts, sign in (((7, 6, 11, 9, 9, 7), 1), ((8, 8, 8, 8, 7, 8), -1)):
            _, _, lower, upper = W["lengths"](counts, counts)
            self.assertGreater(min(sign*lower, sign*upper), 0)


if __name__ == "__main__":
    unittest.main()
