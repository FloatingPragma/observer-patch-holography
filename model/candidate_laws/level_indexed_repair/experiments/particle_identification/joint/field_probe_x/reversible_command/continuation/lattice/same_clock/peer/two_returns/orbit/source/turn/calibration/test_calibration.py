"""Exact record classes, receipt identities, command controls and phase tests."""

from itertools import product
from pathlib import Path
from runpy import run_path
import unittest

R = run_path(str(Path(__file__).with_name("read.py")))


class Calibration(unittest.TestCase):
    def test_long_commands(self):
        transfer = run_path(str(Path(__file__).with_name("transfer.py")))
        self.assertEqual(
            dict(transfer["audit"]()),
            {
                "payments": 1509308,
                "short": 30,
                "extra": 64,
                "continuing": 14,
                "reports": 216,
            },
        )

    def test_books(self):
        result = R["audit"]()
        self.assertEqual(
            dict(result),
            {
                "added": 115980,
                "control": 116076,
                "offset": 348228,
                "turn payments": 618808,
                "translated": 5550,
                "spans": 30,
                "prices": 24,
                "asked": 8,
                "reports": 60,
                "pairs": 4896,
                "active": 16,
                "passive": 16,
            },
        )

    def test_fixed_frequencies(self):
        # A single real clock makes the determinant of any two lifted
        # displacements zero. Full windings preserve this residue.
        for a, b, c, d in product(range(-2, 3), repeat=4):
            det = (1 + 8 * a) * (1 + 8 * d) - (2 + 8 * b) * (5 + 8 * c)
            self.assertEqual(det % 8, 7)
        # The 5:3 ratio has a positive margin, even allowing reversed phases.
        for a, b in ((3, 5), (5, 3)):
            for sign in (-1, 1):
                residue = (a * 5 + sign * b) % 8
                self.assertGreaterEqual(min(residue, 8 - residue), 2)

    def test_hidden_windings(self):
        # Same H gap and two phases. Eight more triples hide eight ordinary turns.
        decode = R["CLOCK"]["triples"]
        for n, j in ((24, 0), (16, 8)):
            self.assertEqual(n + j, 24)
            self.assertEqual(decode((0, 0), (n + j, 2 * n + j)), (0, 0))
        # Beyond the short menu, even exact counts at H permit a second explanation.
        for n, f, h, s in ((24, 0, 0, 0), (23, 2, 1, 1)):
            self.assertEqual((n + h, n + s, 2 * n + f), (24, 24, 48))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    unittest.main()
