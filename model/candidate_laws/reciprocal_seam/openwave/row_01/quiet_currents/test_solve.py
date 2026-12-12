"""End-to-end and small exact checks of the real-valued current reconstruction."""

from collections import Counter
from fractions import Fraction as F
import json
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_01.quiet_currents import solve


class TestCurrents(unittest.TestCase):
    def test_support_and_exact_replay(self):
        data = solve.run()
        self.assertEqual(solve.encode(data), (solve.HERE / "record.json").read_text())
        self.assertEqual(len(json.loads(solve.encode(data))["recipes"]), 481)
        self.assertEqual(data["strict_unknowns"], 5185)
        self.assertEqual(
            [(s["rank"], s["identified"], s["needed"]) for s in data["stages"]],
            [(4856, 447, 21), (4942, 448, 18), (4945, 450, 15)],
        )
        self.assertEqual(
            data["first_with_six_peers"],
            {"rank": 4862, "identified": 450, "needed": 15},
        )
        self.assertEqual(data["interval_identified"], 462)
        self.assertEqual(len(data["interval_queries"]), 10)
        self.assertEqual(data["final_vacancy_readings"], {"-3": 251, "0": 230})
        self.assertEqual(
            Counter((len(c["directions"]), c["joint_halves"]) for c in data["cycles"]),
            {(2, True): 9, (2, False): 5, (3, False): 1},
        )

    def test_signed_unrestricted_real_and_zero_are_both_readable(self):
        # No binary, integer, common or nonpositive dictionary in the inverse.
        labels = [("a", "b"), ("c", "d")]
        a, b = labels
        for x in (0, F(-3, 2), F(6, 5), F(286, 11)):
            y = F(-7, 13)
            banks = [{0: ({a: 1, b: 1}, x + y)}, {1: ({a: 2, b: -1}, 2 * x - y)}]
            _, meters, stages = solve.reconstruct(labels, banks)
            self.assertEqual(len(stages[0][2]), 1)
            self.assertFalse(stages[1][2])
            self.assertEqual(solve.dot(stages[1][1][a][1], meters), x)
            self.assertEqual(solve.dot(stages[1][1][b][1], meters), y)

    def test_inconsistent_sign_fails(self):
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            solve.reconstruct([1], [{1: ({1: 1}, 1), 2: ({1: -1}, 1)}])

    def test_interval_is_separate(self):
        # These two smaller addresses were both vacant.
        a, b = (1427981601, 1427981603), (1427993104, 1427993107)
        for s, n in [(0, 2), (-3, 0), (-6, 2)]:
            basis, measured, phases = solve.reconstruct(
                [a, b], [{0: ({a: 1, b: 1}, s)}]
            )
            self.assertTrue(all(t for t, w in phases[0][1].values()))
            self.assertEqual(len(solve.bound(basis, measured, [a, b])), n)
