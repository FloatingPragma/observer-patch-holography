from fractions import Fraction as F
import json
from math import comb, gcd
import unittest

from . import check


class Waists(unittest.TestCase):
    def test_record(self):
        self.assertEqual(
            check.record(), json.loads((check.HERE / "record.json").read_bytes())
        )
        found = set(check.possible_pairs())
        self.assertEqual(
            found,
            {
                (F(1, 15), 2, F(15, 64)),
                (F(1, 3), 2, F(3, 4)),
                (F(3, 5), 2, F(15, 16)),
                (F(1, 5), 3, F(4, 5)),
            },
        )
        self.assertFalse(
            any(check.M % check.mult(a, 4).denominator == 0 for a, _, _ in found)
        )

    def test_independent_binomial_grid(self):
        # The rational base itself is allowed off the corner grid.
        found = set()
        for d in range(2, 39):
            for m in range(1, d):
                if gcd(m, d) != 1:
                    continue
                legal = []
                for n in range(1, 19):
                    A = sum(
                        comb(n, 2 * j + 1) * m**j * d ** ((n - 1) // 2 - j)
                        for j in range((n + 1) // 2)
                    )
                    B = sum(
                        comb(n, 2 * j) * m**j * d ** (n // 2 - j)
                        for j in range(n // 2 + 1)
                    )
                    v = F(m * A * A, d * B * B) if n % 2 else F(m * d * A * A, B * B)
                    if check.M % v.denominator == 0:
                        legal.append((n, v))
                self.assertLessEqual(len(legal), 2)
                if len(legal) == 2:
                    (j, s), (k, t) = legal
                    found.add((s, F(k, j), t))
        self.assertEqual(found, set(check.possible_pairs()))

    def test_changed_grid(self):
        # Three readings become possible when the odd part contains squares.
        shares = [check.mult(F(1, 3), i) for i in [1, 2, 3]]
        self.assertEqual(shares, [F(1, 3), F(3, 4), F(25, 27)])
        self.assertNotEqual(check.M % 27, 0)
        self.assertTrue(all((9 * check.M) % v.denominator == 0 for v in shares))

    def test_deficit(self):
        for n in (6, check.threshold() - 1, check.threshold()):
            self.assertEqual(
                check.deficit(n), 4 * n - check.M * check.mult(F(n, check.M), 2)
            )


if __name__ == "__main__":
    unittest.main()
