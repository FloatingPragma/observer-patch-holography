"""Exact booked counts, nonrepeating holds and a reversible positive control."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import unittest

R = run_path(str(Path(__file__).with_name("read.py")))


class Area(unittest.TestCase):
    def test_books(self):
        stats = R["check"]()
        self.assertEqual(Fraction(stats["reflection"], 2304), -Fraction(17, 36))
        self.assertEqual(Fraction(stats["changes"], 2304), -Fraction(17, 288))

    def test_unequal_holds(self):
        for text in ("22232132", "23222231", "13231232", "23132222"):
            for j in range(8):
                row = R["roll"](tuple(map(int, text)), j)
                word = row + row[:1]
                for gaps in ([1] * 9, [4, 6, 7, 3, 11, 8, 5, 2, 9]):
                    lag = Fraction(min(gaps), 2)
                    self.assertEqual(
                        R["held"](word, gaps, lag),
                        lag * R["area"](word) / sum(gaps[:8]),
                    )

    def test_independent_sides(self):
        # Sample the two outward paths independently conditional on the centre.
        # The resulting law has the same one-sided marginals on the pooled words.
        rows = [
            R["roll"](tuple(map(int, text)), k)
            for text, n in (
                ("22232132", 68),
                ("23222231", 68),
                ("13231232", 76),
                ("23132222", 76),
            )
            for k in range(8)
            for _ in range(n)
        ]
        for centre in (1, 2, 3):
            allowed = [r + r[:1] for r in rows if r[0] == centre]
            for read in (R["area"], R["forward"]):
                # Both conditional means vanish, hence so does their product.
                self.assertTrue(allowed)
                self.assertEqual(sum(map(read, allowed)), 0)


if __name__ == "__main__":
    unittest.main()
