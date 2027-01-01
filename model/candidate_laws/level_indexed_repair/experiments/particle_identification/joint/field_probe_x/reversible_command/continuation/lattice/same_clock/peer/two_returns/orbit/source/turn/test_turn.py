"""Local decoding, negative controls and both full settlements."""

from pathlib import Path
from runpy import run_path
import unittest

R = run_path(str(Path(__file__).with_name("read.py")))


class LocalTurn(unittest.TestCase):
    def test_replay(self):
        results = R["check"]()
        self.assertEqual((results["payments"], results["balanced"]), (618808, 619808))
        self.assertEqual([results["first", i] for i in range(34, 38)], [2] * 4)
        self.assertEqual([results["Y header", i] for i in (18, 21, 22)], [2, 4, 2])

    def test_live_price_comparison(self):
        lab = R["SOURCE"]["archive"](R["HERE"] / "books.json.gz", R["DIGEST"])[0]
        p, h, d, s, x, f, y = lab["sites"]
        c = {int(k): v for k, v in lab["chart"].items()}
        wheels = tuple(
            R["W"]["wheel"](c, p, u, v, n) for u, v, n in ((s, x, 1), (f, y, 2))
        )
        first = tuple(map(int, "11110120"))

        def answer(t, cost):
            self.assertEqual((t, cost), (37, 2))
            return True

        up, down = R["identify"](wheels, first, answer)
        self.assertEqual((up, down), ((1, 2), (1, 7)))
        self.assertEqual(R["identify"](wheels, first, lambda t, c: False), (down, up))
        with self.assertRaises(ValueError):
            R["identify"](wheels, (0,) * 8, answer)
        # The later local payment counts agree, but H can tell the two apart.
        for fast, dates in (("F", [54, 58]), ("V", [51, 55])):
            run = lab["runs"][fast + "S1"]
            self.assertEqual(
                R["price_strip"](run["bills"], 2, 0), tuple(map(int, "02011111"))
            )
            replies = R["reports"](run, c, p, h, "Y")
            self.assertEqual([t for t in replies if 51 <= t <= 58], dates)


if __name__ == "__main__":
    unittest.main()
