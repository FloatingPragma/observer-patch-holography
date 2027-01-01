"""Quick checks on actual prefixes and one run through the two named payees."""

from pathlib import Path
from runpy import run_path
import unittest

A = run_path(str(Path(__file__).with_name("read.py")))
F, R = A["F"], A["R"]


class Prefixes(unittest.TestCase):
    def test_flight_offsets(self):
        # Two issues at 18 with the receipts two units apart. A two-unit
        # longer flight on the second would force simultaneous issues.
        row = {"words": {"18": "0001", "7": "03", "35": "03"}, "loss": 0}
        roster = {"18": [[7, 35], []], "7": [[], [18]], "35": [[], [18]]}

        def ordered(excess):
            net = A["C"]["graph"](
                row, roster, 0, fixed={(7, 0): 10, (35, 0): 12}, flight_excess=excess
            )
            return A["C"]["solve"](net, 0, 0, True)

        self.assertTrue(ordered(None))
        self.assertTrue(ordered({(18, 35): 1}))
        self.assertFalse(ordered({(18, 35): 2}))
        self.assertTrue(ordered({(35, 18): 2}))
        self.assertTrue(ordered({(18, 35): 2, (18, 7): 2}))

    @classmethod
    def setUpClass(cls):
        cls.original = next(
            iter(
                R["load"](F["HERE"].parent / "books.json.gz", R["T"]["DIGEST"]).values()
            )
        )
        cls.roster = cls.original["roster"]
        cls.replies = R["load"](F["HERE"] / "replies.json.gz", R["DIGEST"])

    def test_receiver_difference(self):
        self.assertEqual(A["prefixes"](self.replies, self.roster), 12)
        for panel in self.replies.values():
            for early in (0, 1):
                for j in (8, 14, 60):
                    results = []
                    for x in (0, 1):
                        y = 0 if x else 1 + int(j == 60)
                        row = panel["arms"][f"{early}/{j}/{x}/{y}"]
                        i = row["after"]["16"]
                        links = {
                            k: t
                            for k, _, t in A["contacts"](row["words"], self.roster, 16)
                        }
                        results.append(
                            tuple(
                                bytes.fromhex(row["words"][str(u)])[: idx + 1]
                                for u, idx in (links[i], links[i + 1])
                            )
                        )
                    self.assertNotEqual(results[0][0], results[1][0])
                    self.assertEqual(results[0][1], results[1][1])

    def test_gap_control(self):
        row = self.original["arms"]["early-full"]
        words = row["words"]
        corrected = A["stamps"](words, 1)
        kinds = set(A["runs"](words, self.roster, corrected))
        self.assertTrue({"201", "12"} <= kinds)
        midpoint = {k: 3 * t for k, t in F["phase"](words, 1)}
        with self.assertRaises(AssertionError):
            list(A["runs"](words, self.roster, midpoint))


if __name__ == "__main__":
    unittest.main()
