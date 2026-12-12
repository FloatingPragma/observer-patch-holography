"""Independent trace, signed-flag and reference controls."""

from fractions import Fraction as F
from itertools import permutations
import json
import unittest

import numpy as np

from ...row_12.forced_response.forced_response import directions, primitive
from .detector import HERE, MASKS, exchange
from .report import report


class Groups(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE / "receipt.json").read_bytes())

    def test_replay(self):
        self.assertEqual(report(), self.data)

    def test_old_trace_code_on_repeated_members(self):
        for rec in self.data["algebra"]["examples"].values():
            copies = [
                tuple(map(int, k)) for k, n in rec["copies"].items() for _ in range(n)
            ]
            expected = (
                {primitive(F(rec["central_x"]), -1)} if rec["parity_even"] else None
            )
            self.assertEqual(directions(3, copies), expected)
        # Include every available mixed summand without a chiral selection.
        self.assertEqual(self.data["all_mixed_summands"]["doublets"], 15)

    def test_distribution_and_copied_path(self):
        # In the signed basis a transposition acts as minus a permutation.
        eye = np.eye(4)
        H = np.asarray(MASKS) / 2
        P = H.T @ np.diag([1, 0, 0, 0]) @ H
        obs = self.data["material"]
        for a, b, *row in obs["odd_by_pair"]:
            U = eye.copy()
            U[[a, b]] = U[[b, a]]
            actual = np.diag(H @ (eye + U) @ H.T / 2)
            np.testing.assert_array_equal(actual, [float(F(x)) for x in row])
        self.assertEqual(np.trace(P @ P), 1)
        self.assertEqual(
            np.trace(P @ np.diag(P.diagonal())),
            float(F(obs["copy_double_then_retest"])),
        )
        self.assertEqual(np.linalg.matrix_rank(eye - P), 3)
        self.assertEqual(np.trace(P) / 4, float(F(obs["fixed_double_after_odd"])))

    def test_all_orders_keep_the_same_endpoint_record(self):
        for word in permutations((1, 2, 3, 6)):
            src = word, (2, -7, 11)
            for i in (0, 1):
                self.assertEqual(
                    exchange(src, [i, i + 1, i]), exchange(src, [i + 1, i, i + 1])
                )
            self.assertEqual(exchange(src, [0, 2]), exchange(src, [2, 0]))
            self.assertEqual(exchange(src, [0, 1, 2, 2, 1, 0]), src)

    def test_changed_current_really_moves(self):
        obs = self.data["material"]
        self.assertEqual(F(obs["colour_and_four_odd"]), F(1, 500))
        self.assertEqual(F(obs["four_odd_without_colour_gate"]), F(1, 50))
        changes = self.data["altered_table_controls"]
        self.assertEqual(
            len({F(a["alternate_double_colour_swap"]) for a in changes}), 4
        )
        self.assertTrue(all(a["same_detector"] for a in changes))

    def test_weak_dial_remains_free(self):
        # For x=2/3 the centre has zero trace. Opposite weak shifts still
        # leave the abelian cubic and gravitational traces zero.
        assignments = self.data["algebra"]["examples"]["one_plus_three"]["copies"]
        for eta in (F(0), F(1, 2), F(2, 3), F(1)):
            charges = []
            for code, n in assignments.items():
                c, j = map(int, code)
                weak = ([0], [-eta, eta - 1], [-1])[j]
                charges.extend([F(c, 3) + w for w in weak] * (n * [1, 3, 3, 1][c]))
            self.assertEqual(sum(charges), 0)
            self.assertEqual(sum(q**3 for q in charges), 0)


if __name__ == "__main__":
    unittest.main()
