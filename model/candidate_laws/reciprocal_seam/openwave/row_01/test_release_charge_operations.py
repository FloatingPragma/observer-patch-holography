"""Exercise the driven current on balanced cuts and distinguish a colour-changing control."""

from fractions import Fraction
from itertools import combinations
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_01 import release_charge_operations as study


class DrivenChargeTest(unittest.TestCase):
    def test_return_and_curl_on_every_cut_of_a_balanced_preparation(self):
        # A double at home, a vacant partner, three colour compensators.
        # One compensator is parked at the receiver throughout the round trip.
        home, receiver, partner = 0, 1, 2
        edges = [(home, receiver), (receiver, partner), (partner, home), (home, 3), (home, 4)]
        for incoming in (4, 5):
            field = ElectricField(edges, {(home, j): -1 for j in (receiver, 3, 4)}, faces=[(0, 1, 2)])
            matter = [6, 1, 0, 1, 1]
            birth = next(t for t in repair_terms(6, 0) if t.left == incoming)
            field.apply_term(home, partner, birth)
            matter[home], matter[partner] = birth.left, birth.right
            send = swap_term(matter[home], matter[receiver], field.read(home, receiver))
            field.apply_term(home, receiver, send)
            outgoing = 9 - incoming  # The opposite weak component at the receiver.
            returned = swap_term(send.left, outgoing, field.read(home, receiver))
            matter[home], matter[receiver] = returned.left, returned.right
            field.apply_term(home, receiver, returned)
            source = CHARGE_THIRDS[outgoing] - CHARGE_THIRDS[incoming]
            for _ in range(3):
                for n in range(len(matter) + 1):
                    for cut in combinations(range(len(matter)), n):
                        material = sum(CHARGE_THIRDS[matter[v]] for v in cut)
                        flux = field.enclosed(cut)
                        self.assertEqual(material - flux, source if receiver in cut else 0)
                        self.assertEqual(Fraction(flux).denominator, 1)
                field.step()

    def test_colour_converting_swap_fails_the_release_selection_rule(self):
        turn = np.eye(5)
        turn[[0, 4]] = turn[[4, 0]]
        with self.assertRaisesRegex(ValueError, "exchanges weak and colour"):
            study.flip_probabilities(turn[None])
        # In this changed terminal law the same outward and return swaps
        # expose a nonintegral drive measured in units of e.
        record = study.booking(5, 0, 1)
        self.assertEqual(record["receiver_drive"], 4)
        self.assertEqual(record["gauss_residual_changes_home_receiver"], [0, -4])

    def test_compiled_ballots_and_released_comparisons(self):
        self.assertTrue(matches(study.HERE / "release-charge-operations.json", study.report()))
