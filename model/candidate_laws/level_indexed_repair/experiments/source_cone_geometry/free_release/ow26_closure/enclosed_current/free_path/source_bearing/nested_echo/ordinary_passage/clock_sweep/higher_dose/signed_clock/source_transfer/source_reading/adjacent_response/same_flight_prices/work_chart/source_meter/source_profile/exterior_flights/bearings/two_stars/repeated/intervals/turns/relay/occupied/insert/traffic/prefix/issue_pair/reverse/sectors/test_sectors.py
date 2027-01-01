"""The registered rotation and the proposed calendar use the same receipts."""

from pathlib import Path
from runpy import run_path
import unittest


class Sectors(unittest.TestCase):
    def test_marks(self):
        totals = run_path(str(Path(__file__).with_name("marks.py")))["check"]()
        self.assertEqual(dict(totals), {25: 72, 26: 72, 48: 72})

    def test_replay(self):
        counts = run_path(str(Path(__file__).with_name("read.py")))["check"]()
        self.assertEqual([counts[u].total() for u in (7, 29)], [15050, 12258])


if __name__ == "__main__":
    unittest.main()
