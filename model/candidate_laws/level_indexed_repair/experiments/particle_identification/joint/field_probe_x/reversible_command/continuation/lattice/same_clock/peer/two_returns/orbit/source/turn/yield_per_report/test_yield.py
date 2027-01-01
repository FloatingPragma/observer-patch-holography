"""Measured bills, both report registers and the end-of-turn controls."""

from pathlib import Path
from runpy import run_path
import unittest


class ReportYieldTest(unittest.TestCase):
    def test_all_openings(self):
        replay = run_path(str(Path(__file__).with_name("read.py")))
        self.assertEqual(replay["check"](), (618808, 48, 16, 8))


if __name__ == "__main__":
    unittest.main()
