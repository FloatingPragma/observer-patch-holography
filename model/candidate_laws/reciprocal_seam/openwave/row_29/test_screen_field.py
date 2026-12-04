"""Controls for the electric direction inferred from a local signed star."""

import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_29 import screen_field as study


class ScreenFieldTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, charts = study.camera_charts()
        cls.record = study.local_transfer(charts["archived_enrollment"])
        cls.q = np.array([[2, -1], [-1, 2]])

    def test_equal_axes_have_zero_longitudinal_part_and_reverse_with_the_same_error(self):
        for k in (np.array([.2, .2]), np.array([-.31, .12])):
            positive = study.reconstructed(k, self.record, self.q)
            np.testing.assert_allclose(positive, study.reconstructed(-k, self.record, self.q), atol=1e-14)
            if k[0] == k[1]:
                self.assertAlmostEqual(positive[2], 0)
            self.assertGreater(positive[1], 0)
            self.assertLess(positive[3], positive[0]**2 / 24)

    def test_long_wave_limit_resolves_the_frequency_below_cosine_precision(self):
        for scale in (1e-10, 1e-160):
            radius, loss, longitudinal, gradient_error = study.reconstructed(
                scale * np.array([1., -2.]), self.record, self.q)
            self.assertGreater(radius, 0)
            for residual in (loss, longitudinal, gradient_error):
                self.assertLess(abs(residual), 1e-14)

    def test_outside_the_band_and_reversed_seam(self):
        for k in (np.zeros(2), np.ones(2)):
            with self.assertRaisesRegex(ValueError, "finite error bound"):
                study.reconstructed(k, self.record, self.q)
        bad = {**self.record, "signed_transfer_rows": [row[:] for row in self.record["signed_transfer_rows"]]}
        bad["signed_transfer_rows"][0][0] *= -1
        with self.assertRaisesRegex(ValueError, "Unpaired face phases"):
            study.reconstructed(np.array([.2, -.1]), bad, self.q)
