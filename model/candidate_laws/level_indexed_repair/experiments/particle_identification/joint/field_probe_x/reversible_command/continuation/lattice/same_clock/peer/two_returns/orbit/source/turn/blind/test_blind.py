"""Check the masked observation, the edge cases and each later reply."""

from pathlib import Path
from runpy import run_path
import unittest

R = run_path(str(Path(__file__).with_name("read.py")))


class Anonymous(unittest.TestCase):
    def test_tables(self):
        for lab in R["SOURCE"]["archive"](
            R["HERE"] / "books.json.gz", R["DIGESTS"]["books"]
        ):
            p, _, _, s, x, _, _ = lab["sites"]
            chart = {int(k): v for k, v in lab["chart"].items()}
            for n in (8, 9):
                index = R["table"](chart, p, s, x, n)
                self.assertEqual(set(index.values()), set(range(8)))
                with self.assertRaises(ValueError):
                    R["decode"](index, (2,) * 13)
                width = 12 if n == 8 and p == 1728332 else 13
                self.assertEqual(len({word[:width] for word in index}), 8)
                self.assertEqual(len({word[: width - 1] for word in index}), 7)
                self.assertTrue(
                    all(R["decode"](index, key) == a for key, a in index.items())
                )

    def test_coverage(self):
        for grant, first_shortfall in ((8, 12), (9, 14)):
            self.assertEqual(
                next(i for i in range(1, 16) if grant + (i - 1) // 3 < i),
                first_shortfall,
            )

    def test_full_replay(self):
        stats, runs = R["check"]()
        self.assertEqual(
            dict(stats),
            {
                "books": 777176,
                "edge": 154968,
                "offset": 577164,
                ("books", 24): 40,
                ("books", 25): 40,
                ("edge", 24): 4,
                ("edge", 25): 8,
                ("offset", 26): 40,
                ("offset", 27): 20,
                "hidden": 1,
                "invalid": 1,
                "missed if H omitted": 40,
                "matched P": 20,
                "matched X": 40,
                "traced": 108,
                "crossed": 2,
            },
        )
        expected = {
            "U30": ("1111010100101", (78, 86)),
            "W43": ("1111010100100", (73, 81)),
        }
        for name, (bits, dates) in expected.items():
            sizes, q0, actual = runs[662994, name, 25]
            self.assertEqual("".join(str(c - 2) for c in sizes), bits)
            self.assertEqual((q0, actual), (15, dates))
            self.assertEqual(
                runs[662994, name, 26], (sizes, 15, tuple(i + 1 for i in actual))
            )


if __name__ == "__main__":
    unittest.main()
