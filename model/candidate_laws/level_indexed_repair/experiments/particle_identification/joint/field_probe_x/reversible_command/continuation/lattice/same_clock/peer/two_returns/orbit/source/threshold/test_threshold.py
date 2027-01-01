"""Full history, H's early reading and an independent passive-mark control."""

from pathlib import Path
from runpy import run_path
import unittest

R = run_path(str(Path(__file__).with_name("read.py")))


class Threshold(unittest.TestCase):
    def test_settlement(self):
        self.assertEqual(R["check"](), ((662999, 29, 114752), (1728345, 30, 108656)))

    def test_decision_at_next_triple(self):
        for lab in R["archive"]():
            p, h = lab["sites"][:2]
            code = 3 + lab["chart"][str(h)][1].index(p)
            n = lab["n"]
            for key, run in lab["runs"].items():
                word = bytes.fromhex(run["words"][str(h)])
                groups = word.split(R["TRIPLE"])
                self.assertTrue(all(code in g for g in groups[:n]))
                self.assertEqual(code not in groups[n], key == "YX")

    def test_marks_are_audited_even_when_ordinary_books_match(self):
        for lab in R["archive"]():
            chart = {int(k): v for k, v in lab["chart"].items()}
            lab["runs"]["YX"]["marks"][0][0] += 1
            with self.assertRaises(AssertionError):
                R["replay"](lab, chart, "YX")


if __name__ == "__main__":
    unittest.main()
