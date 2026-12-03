"""Check the restricted inverse against all electric seams and magnetic faces."""

from dataclasses import replace
from fractions import Fraction
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_04.phase_echo import (
    face_gram, kick, minimum_return, read_echo, relative_record,
)
from model.candidate_laws.reciprocal_seam.openwave.row_04.released_phase import (
    density_on, field_word, load_chart, opposite_x, prepare,
)


class PhaseEchoTest(unittest.TestCase):
    def test_full_aperture_distinguishes_fixed_and_lag_matched_translations(self):
        chart = load_chart()
        a, b = chart.source
        electric = set(range(len(chart.edges)))
        magnetic = set(range(len(chart.faces)))
        for booked in (False, True):
            limbs = prepare(chart, booked)
            endpoints = (a, chart.receiver if booked else b)

            def observed_shift():
                upper, lower = (next(s.field for s in limbs if s.left_at_birth == tag) for tag in (4, 5))
                return tuple(tuple(x-y for x, y in zip(u, l, strict=True))
                             for u, l in zip(field_word(chart, upper), field_word(chart, lower), strict=True))

            def read(terms, shift):
                rho = density_on(chart, terms, endpoints, electric, magnetic, translation=shift)
                return opposite_x(rho)

            at_birth = observed_shift()
            self.assertEqual(read(limbs, at_birth), 1)
            for limb in limbs:
                limb.field.step()
            at_tick_one = observed_shift()
            self.assertTrue(any(at_tick_one[1]))
            self.assertEqual(read(limbs, at_birth), Fraction(1, 2))
            self.assertEqual(read(limbs, at_tick_one), 1)
            wrong_sign = tuple(tuple(-x for x in part) for part in at_tick_one)
            self.assertEqual(read(limbs, wrong_sign), Fraction(1, 2))
            flipped = [replace(s, amplitude=-s.amplitude) if s.left_at_birth == 5 else s for s in limbs]
            self.assertEqual(read(flipped, at_tick_one), 0)
            copied = [replace(s, collar=(s.collar, s.left_at_birth)) for s in limbs]
            self.assertEqual(read(copied, at_tick_one), Fraction(1, 2))

    def test_masked_inverse_against_individual_seams(self):
        chart = load_chart()
        gram = face_gram(chart)
        limbs = prepare(chart, True)
        opening = relative_record(chart, limbs)
        for limb in limbs:
            for _ in range(3):
                limb.field.step()
        word = relative_record(chart, limbs)
        first, second = (next(s for s in limbs if s.left_at_birth == tag) for tag in (4, 5))
        first_word = field_word(chart, first.field)
        second_word = field_word(chart, second.field)
        electric, magnetic = (tuple(x - y for x, y in zip(l, r, strict=True))
                              for l, r in zip(first_word, second_word, strict=True))
        oriented = [tuple((chart.edges.index(tuple(sorted((a, b)))), 1 if a < b else -1)
                          for a, b in zip(f, f[1:] + f[:1], strict=True)) for f in chart.faces]
        for mask in range(8):
            e, b = list(electric), list(magnetic)
            for j, rim in enumerate(oriented):
                if mask & (1 << j):
                    for i, sign in rim:
                        e[i] -= Fraction(sign, 3) * b[j]
            curl = tuple(sum(sign * e[i] for i, sign in rim) for rim in oriented)
            for j, reading in enumerate(curl):
                if mask & (1 << j):
                    b[j] += reading / 3
            self.assertEqual(kick(word, gram, mask, inverse=True), (curl, tuple(b)))
        self.assertEqual(minimum_return(opening, word, 3, gram), 6)

    def test_adjoint_recovers_phase_after_all_sharp_records_return(self):
        chart = load_chart()
        for booked in (False, True):
            wrong = read_echo(chart, booked, 1, forward_twist=True)
            right = read_echo(chart, booked, 1, forward_twist=True, inverse_twist=True)
            self.assertEqual(wrong.diagonal(), right.diagonal())
            self.assertEqual(opposite_x(wrong), 0)
            self.assertEqual(opposite_x(right), 1)
            self.assertEqual(opposite_x(read_echo(chart, booked, 1, copy_bit=True)), Fraction(1, 2))
            self.assertEqual(opposite_x(read_echo(chart, booked, 1, phase_flip=True)), 0)
