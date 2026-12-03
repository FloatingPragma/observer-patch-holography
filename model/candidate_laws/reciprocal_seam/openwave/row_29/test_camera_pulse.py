"""Controls for the signed magnetic arrival reader and the native launch."""

from fractions import Fraction
import unittest

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_29 import camera_pulse as study


class CameraPulseTest(unittest.TestCase):
    def test_exact_native_arrival_and_finite_thresholds(self):
        data = study.result()
        self.assertTrue(study.matches(study.OUT, data))
        rows = data["receivers"]
        self.assertEqual(len(rows), 188)
        self.assertEqual([sum(row[i] is not None for row in rows) for i in (1, 3, 4, 5)],
                         [103, 78, 103, 103])
        self.assertEqual(rows[data["launch_face"]][1:], [1, "-6", 1, 1, 1])
        self.assertEqual(rows[47][1:], [16, "-7/205891132094649", None, 31, 18])

    def test_separate_face_and_reoriented_receiver(self):
        # A chain of three triangular faces and one unconnected receiver.
        original = ((0, 1, 2), (1, 3, 2), (1, 4, 3), (6, 7, 8))
        for orientation in (1, -1):
            faces = (*original[:2], original[2][::orientation], original[3])
            incidence = study.signed_incidence(faces)
            current = {e: 3 * s for e, entries in incidence.items() for i, s in entries if i == 0}
            fields = [ElectricField(incidence, {e: sign * v for e, v in current.items()}, faces=faces)
                      for sign in (0, 1, -1)]
            expected = study.first_front(faces, 0)
            rows = study.observe(faces, fields, 3, (Fraction(0), Fraction(1, 9)))
            self.assertEqual(expected, {0: (1, -3), 1: (1, 1), 2: (2, Fraction(orientation, 9))})
            self.assertEqual(rows, [[1, "-3", 1, 1], [1, "1", 1, 1],
                                    [2, str(Fraction(orientation, 9)), 2, 2], [None, None, None, None]])

    def test_zero_archive_branch_cannot_launch_the_charged_loop(self):
        camera, edges, faces, launch = study.load_chart()
        birth, = [g for g in camera["gateways"] if tuple(g[:2]) == study.SOURCE]
        with self.assertRaisesRegex(ValueError, "transfer a full negative charge"):
            study.prepare_arms(edges, faces, [*birth[:-1], 0], launch)
