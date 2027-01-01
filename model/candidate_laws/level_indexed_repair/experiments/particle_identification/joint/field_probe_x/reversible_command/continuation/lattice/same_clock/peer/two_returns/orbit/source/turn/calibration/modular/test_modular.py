"""Check the two clock comparisons and the finite matrix implications."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import unittest

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "read.py"))
J = run_path(str(HERE / "joint.py"))


class ModularClock(unittest.TestCase):
    def test_sweep(self):
        stats, decoder = H["audit"]()
        self.assertEqual(
            dict(stats),
            {
                "new payments": 425777,
                "archive": 112,
                "new": 20,
                "outside": 2,
                "short": 24,
            },
        )
        self.assertEqual(
            [decoder[d] for d in (41, 40, 39, 38, 36, 35, 34, 33, 31, 32, 30)],
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 8, 9],
        )

    def test_direct(self):
        direct = run_path(str(HERE / "direct.py"))
        stats, gaps = direct["audit"]()
        self.assertEqual(
            dict(stats),
            {"payments": 116822, "to H": 2221, "to P": 2270, "wrong close": 1},
        )
        self.assertEqual(
            max(abs(h - p * Fraction(39, 38)) for h, p in gaps.values()),
            Fraction(39, 19),
        )

    def test_joint(self):
        self.assertEqual(
            J["audit"](), {662994: (0, 16, 16, 32), 1728332: (8, 8, 8, 40)}
        )
        tables = [(u, 16 - u, 16 - u, 32 + u) for u in range(17)]
        self.assertEqual(list(filter(J["compatible"], tables)), [J["PAIR"]])
        weights = J["PAIR"]
        for mid in (1, 2):
            self.assertEqual([weights[i] // 4 for i in (0, mid, 3)], [1, 3, 9])
            for sector in range(3):
                # Exponents of the third root of unity in the chosen probe.
                self.assertEqual(
                    [(sector * k + e) % 3 for k, e in enumerate((0, 1, 2))],
                    [((sector + 1) * k) % 3 for k in range(3)],
                )

    def test_overlap(self):
        # Direct sum of one shared and two independent qubits.
        mass = (2, 6, 1, 3, 3, 9)
        b = (0, 1, 0, 0, 1, 1)
        c = (0, 1, 0, 1, 0, 1)
        fb = (1, 0, 4, 5, 2, 3)
        fc = (1, 0, 3, 2, 5, 4)
        for bit, flip in ((b, fb), (c, fc)):
            for i, k in enumerate(flip):
                self.assertEqual(flip[k], i)
                self.assertNotEqual(bit[i], bit[k])
                if bit[i] == 0:
                    self.assertEqual(mass[k], 3 * mass[i])
        census = [(b[i], c[i]) for i, n in enumerate(mass) for _ in range(n)]
        self.assertEqual(J["counts"](census, 0, 1), (3, 3, 3, 15))
        self.assertEqual(
            Fraction(sum(mass[i] * c[k] for i, k in enumerate(fb)), sum(mass)),
            Fraction(7, 12),
        )


if __name__ == "__main__":
    unittest.main()
