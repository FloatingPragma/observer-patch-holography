"""Cross-check without solving the spectral problem or reading a branch of the controller."""

from fractions import Fraction as F
from itertools import product, permutations
import json
from math import exp
import unittest

from . import measure as a, separation as b


class CameraTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.docs = json.loads((a.HERE / "record.json").read_bytes())
        cls.cuts = json.loads((a.HERE / "separation.json").read_bytes())

    def test_evidence(self):
        self.assertEqual(json.loads(json.dumps(a.run())), self.docs)
        self.assertEqual(json.loads(json.dumps(b.run())), self.cuts)

    def test_exchange_pointers(self):
        # Enumerate edge events by weak positions, directly from the published paths.
        for case in self.docs["layouts"]:
            sites = case["sites"]
            for p, name in enumerate("NP"):
                result = case[name]
                raw = 0
                for row in result["resolved"]:
                    i, j = map(sites.index, row["pair"])
                    path = row["path"]
                    s = F(row["gradient_lower"])
                    # Closed-form overlap lower bound, no use of response().
                    self.assertTrue(0 < s <= len(path) - 1)

                    def floor(d):
                        return exp(
                            -float(len(path) - 1 - s)
                            * d
                            * d
                            * 3
                            / (72 * (27 / 4) ** 0.5)
                        )

                    if i // 3 == j // 3:
                        lo, hi = 1, 2
                        score = (
                            2 / 9 * (lo * floor(1) + hi * floor(4))
                            if not p
                            else 2 / 9 * (hi * floor(1) + lo * floor(4))
                        )
                    else:
                        score = 2 / 27 * floor(3)
                    self.assertLessEqual(float(F(row["score_lower"])), score + 1e-12)
                    self.assertAlmostEqual(
                        float(F(row["score_lower"])), score, places=4
                    )
                    raw += score
                self.assertGreater(raw, 7)
                self.assertAlmostEqual(
                    raw, float(F(result["lower"]["weighted"][2])), places=3
                )
                self.assertEqual(sum(map(F, result["radial_e"])), p)
                self.assertEqual(sum(map(F, result["outer_focus"]["radial_e"])), p)
                self.assertLess(F(case["N"]["outer_focus"]["radial_e"][0]), 0)

    def test_outer_three_alone(self):
        # Side x-y-z, with probe on x. A path to the middle may leave at y or z.
        # The first link x-y is charged by x and its balancing probe alone.
        for p, name in enumerate("NP"):
            for d, r in [(0, 1), (4, 5), (1, 1)]:
                reply = [F(), F()]
                cost = [F(), F()]
                for q, w in [(0, 5 if p else 1), (-3, 1 if p else 5)]:
                    for x, y, z in set(permutations([1, 1, q])):
                        p1 = F(r + (d if x == 1 else -d), 2 * r)
                        for i, (alpha, c) in enumerate(
                            [
                                (1 - p1, (y - 3 * p) ** 2 - (x - 3 * p) ** 2 + z * z),
                                (p1, x * x),
                            ]
                        ):
                            reply[i] += w * alpha / 18
                            cost[i] += w * alpha * c / 324
                self.assertEqual(
                    sum(cost), F(19 - 12 * p, 108) - F(26 - 6 * p, 108) * F(d, r)
                )
                if d != 4:
                    continue
                for w in self.cuts:
                    trial = w[name]["binary"]["strategies"]["unsharp"]
                    for i, t in enumerate(trial["replies"]):
                        self.assertEqual(F(t["probability"]), reply[i])
                        self.assertEqual(F(t["mean_given_reply"]), cost[i] / reply[i])
                        self.assertGreater(F(t["weighted_score"]), 7)
                        self.assertGreater(F(t["highest_work"]), 0)

    def test_how_much_the_pointer_records(self):
        # For each of 81 words, flip one ternary coordinate. Only the first
        # weak position changes the "is colour at x" answer.
        words = list(product(range(3), repeat=4))
        edges = [
            (x, y)
            for x in words
            for y in words
            if sum(i != j for i, j in zip(x, y)) == 1
        ]

        def c(x):
            return x[0] != 0

        self.assertEqual(sum(c(x) != c(y) for x, y in edges), 108)
        for sign in (True, False):

            def amp(x):
                return 3 if c(x) == sign else 1

            contrast = F(
                sum(amp(x) * amp(y) for x, y in edges), sum(amp(x) ** 2 for x in words)
            )
            self.assertEqual(contrast, F(144, 19) if sign else F(80, 11))
        for w in self.cuts:
            for name in "NP":
                record = w[name]
                self.assertEqual(F(record["fixed"]), F(record["single"]))
                regimes = record["binary"]["strategies"]
                self.assertEqual(F(regimes["unsharp"]["score"]), F(112, 15))
                self.assertEqual(F(regimes["sharp"]["score"]), F(20, 3))
                self.assertGreater(F(regimes["uninformed"]["mean"]), 0)
