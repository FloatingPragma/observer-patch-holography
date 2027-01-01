"""The registered rotation and the proposed calendar use the same receipts."""

from pathlib import Path
from runpy import run_path
import unittest


class Sectors(unittest.TestCase):
    def test_replay(self):
        counts = run_path(str(Path(__file__).with_name("read.py")))["check"]()
        self.assertEqual([counts[u].total() for u in (7, 29)], [15050, 12258])


if __name__ == "__main__":
    unittest.main()
