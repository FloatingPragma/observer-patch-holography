"""The exterior receivers pair each signed outlet reading with its own local clock."""

from fractions import Fraction
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response import field_control as field


class ReceivingClockTest(unittest.TestCase):
    def setUp(self):
        face = [5, 6, 8, 2, 1, 4]
        hand = field.clock_hand(face, (5, 6))
        self.tape = [(next(hand), Fraction(mark == 3)) for mark in range(field.WINDOW+1)]

    def test_arrival_follows_local_word_even_with_reordered_records(self):
        positive = field.decode_tape(reversed(self.tape))
        sham = field.decode_tape([(word, Fraction(0)) for word, _ in self.tape])
        self.assertEqual(field.first_departures([positive], [sham]), ([3], [Fraction(1)]))

    def test_missing_duplicate_and_out_of_aperture_marks_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "Missing"):
            field.decode_tape(self.tape[1:])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            field.decode_tape([*self.tape[:-1], self.tape[0]])
        later = next(word for word, mark in field.clock_decoder().items() if mark == field.WINDOW+1)
        with self.assertRaisesRegex(ValueError, "outside"):
            field.decode_tape([*self.tape[:-1], (later, Fraction(0))])
        with self.assertRaisesRegex(ValueError, "outside"):
            field.decode_tape([*self.tape[:-1], ((Fraction(1000), Fraction(-2000)), Fraction(0))])
