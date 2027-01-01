"""Exact receipt, preparation and clock checks."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import unittest

HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "verify.py"))


class Detector(unittest.TestCase):
    def test_all_mounts(self):
        total, counts, leak = V["check"]()
        self.assertEqual(total, 114176)
        self.assertEqual((counts["slow0"], counts["slow1"]), (8, 16))
        self.assertEqual((leak[0], leak[1]), (F(3, 4), F(1, 2)))

    def test_example(self):
        labs = V["J"]["SRC"]["archive"](HERE / "books.json.gz", V["DIGEST"])
        for lab in labs[1:]:
            shot = lab["trials"]["50"]
            self.assertEqual(shot["before"]["33363970"], "1c")
            self.assertEqual(shot["before"]["33360927"], "2b")
            self.assertEqual(shot["runs"]["010"]["32674306"], "2b1c383d39")
            self.assertEqual(shot["runs"]["011"]["32674306"], "3b1c383d39")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    unittest.main()
