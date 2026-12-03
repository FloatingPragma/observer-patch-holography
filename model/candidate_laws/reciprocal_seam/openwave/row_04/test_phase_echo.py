"""Check the restricted inverse against all electric seams and magnetic faces."""

from fractions import Fraction
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_04.phase_echo import (
    face_gram, kick, minimum_return, read_echo, relative_record,
)
from model.candidate_laws.reciprocal_seam.openwave.row_04.released_phase import (
    field_word, load_chart, opposite_x, prepare,
)


class PhaseEchoTest(unittest.TestCase):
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
