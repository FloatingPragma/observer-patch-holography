"""Independent Euclidean chord and detector perturbations for angular radar."""

from math import floor, pi, sin
from unittest import TestCase

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer import angular_radar as radar


class AngularRadarTests(TestCase):
    def test_acquisition(self):
        self.assertTrue(matches(radar.RECEIPT, radar.experiment()))

    def test_reconstruct_from_flat_chords_with_an_unknown_clock_phase(self):
        for radius in (2, 9.5):
            def counts(angle):
                return [floor(0.75 + 4*radius*sin((angle + i*float(radar.STEP))/2)
                              / float(radar.TICK)) for i in (-1, 0, 1)]

            calibration = {"return_counts": counts(pi/2),
                           "center_sight_count": floor((pi/4) / float(radar.SIGHT_UNIT))}
            target = counts(2*pi/3)
            inferred, _, bearing, bend = radar.survey(calibration, target)
            self.assertIn(radius, inferred)
            self.assertIn(pi/6, bearing)
            self.assertIn(0, bend)
            # A common delay cancels in the angular differences.
            self.assertEqual(radar.endpoints(radar.slowness_counts(target)),
                             radar.endpoints(radar.slowness_counts([v + 830 for v in target])))
            with self.assertRaises(ValueError):
                radar.slowness_counts(list(reversed(target)))

    def test_exterior_interval_on_analytic_flat_angles(self):
        for sine, angle in ((0.5, 2*pi/3), (2**-0.5, pi/2)):
            self.assertIn(angle, radar.separation_bounds(0, sine))
