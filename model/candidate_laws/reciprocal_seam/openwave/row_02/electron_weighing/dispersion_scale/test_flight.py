import itertools
import hashlib
import json
import math
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).parent


class ServiceFlight(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((HERE / "flight.json").read_text())

    def test_terminal_for_every_order(self):
        # After its first move the occupied word can never reverse. A crossed
        # bond has spent its only service. Use order ranks, not swap updates.
        home = self.receipt["path"].index(self.receipt["launch"])
        ends = []
        for order in itertools.permutations(range(5)):
            rank = {bond: pos for pos, bond in enumerate(order)}
            direction = 1 if rank[home] < rank[home - 1] else -1
            bond = home if direction == 1 else home - 1
            last = -1
            end = home
            while bond in rank and rank[bond] > last:
                end += direction
                last, bond = rank[bond], bond + direction
            ends.append(end)
        self.assertEqual(self.receipt["hits_lexicographic_edge_order"], ends)
        self.assertEqual(self.receipt["orders"], len(ends))

    def test_closed_form_tails(self):
        # k successive bonds must occur in increasing order and the bond on
        # the opposite side of home can occupy any slot after the first.
        counts = self.receipt["endpoint_totals"]
        total = sum(counts)
        self.assertEqual(total, math.factorial(5))
        self.assertEqual(counts[2], 0)
        for k in (1, 2):
            self.assertEqual(Fraction(sum(counts[:3-k]), total),
                             Fraction(k, math.factorial(k + 1)))
        for k in (1, 2, 3):
            self.assertEqual(Fraction(sum(counts[2+k:]), total),
                             Fraction(k, math.factorial(k + 1)))

    def test_independent_hand_and_one_load_electric_cut(self):
        for key, hit in (("left_to_right", 1), ("right_to_left", 3), ("transport_held", 2),
                         ("clock_held", 1)):
            panel = self.receipt[key]
            expected_hand = [1] * 6 if key == "clock_held" else [1, 0, 1, 0, 1, 0]
            self.assertEqual(panel["clock"], expected_hand)
            self.assertEqual(panel["hit"], hit)
            self.assertEqual(panel["terminal_by_receiver"],
                             [[1, -3] if j == hit else [0, 0] for j in range(6)])
        self.assertTrue(set(self.receipt["clock_owners"]).isdisjoint(self.receipt["path"]))

    def test_force_reversal_on_the_measured_words(self):
        hits = self.receipt["hits_lexicographic_edge_order"]
        encoded = json.dumps(hits, separators=(",", ":")).encode("ascii")
        for panel in self.receipt["winding_comparisons"]:
            slope = Fraction(panel["orientation"], 2)
            for cal in panel["calibration"]:
                before, after = map(Fraction, cal["flux_before_after"])
                self.assertEqual(after - before, 3)
                self.assertEqual(Fraction(cal["work"]), (after**2 - before**2) / 36)
                self.assertEqual(Fraction(cal["work"]), cal["orientation"] * slope)
            common = hashlib.sha256(encoded).hexdigest()
            self.assertEqual(panel["hit_sequence_sha256"], common)
            self.assertEqual(panel["orders_compared"], math.factorial(5))
            self.assertEqual(panel["work_totals"], Counter(str((j - 2) * slope) for j in hits))
            self.assertEqual(panel["ascending_descending"],
                             [{"hit": h, "electric_work": str((h - 2) * slope)}
                              for h in (hits[0], hits[-1])])

    def test_odd_gain_and_subdivision(self):
        # On an odd dressed exchange mode the relative phase is exp(-i*pi*g*t).
        # Reduce it in half-turns. Equal odd-mode phases imply equality of the
        # full contact, including observations in a coherent basis.
        def phase(gain, time):
            return (gain * time) % 2

        for time in range(17):
            for gain in (1, 3, 5, 33):
                self.assertEqual(phase(gain, time), phase(1, time))
        for denom in (2, 3, 4, 12):
            for j in range(denom + 1):
                self.assertEqual(phase(1, Fraction(j, denom)),
                                 phase(1 + 2 * denom, Fraction(j, denom)))
        third = Fraction(1, 3)
        for gain, transfer in ((1, Fraction(1, 4)), (3, Fraction(1)), (7, Fraction(1, 4))):
            # cos(pi*x) for the phase residues used here, exactly.
            cosine = {third: Fraction(1, 2), 1: -1}[phase(gain, third)]
            self.assertEqual((1 - cosine) / 2, transfer)


if __name__ == "__main__":
    unittest.main()
