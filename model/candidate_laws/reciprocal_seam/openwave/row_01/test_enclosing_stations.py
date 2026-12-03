"""Distance, refusal and calibration controls for the exterior charge receiver."""

from fractions import Fraction
from itertools import product
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_01.enclosing_stations import decode, enclosure, reports
from model.candidate_laws.reciprocal_seam.openwave.row_01.spatial_charge_source import HELD, PRIMARY, source_camera


class StationTests(unittest.TestCase):
    def test_distance_for_every_local_fault_pattern(self):
        half = Fraction(-1, 2)
        # A half reading is a legitimate symbol. Exercise errors aimed at a
        # whole-unit alternative and independent missing reports simultaneously.
        for word in product((half, -1, None), repeat=7):
            errors, erasures = word.count(-1), word.count(None)
            if 2 * errors + erasures < len(word):
                self.assertEqual(decode(word, errors), half)
        self.assertIsNone(decode([-1, 0, None], 1))
        self.assertIsNone(decode([-1, -1, 0, 0, 1], 1))
        self.assertIsNone(decode([None], 0))

    def test_unreported_seam_erases_its_rim(self):
        rims = (((('a', 'b'), -1), (('b', 'c'), 1)), ((('d', 'e'), 1),))
        flux = {('a', 'b'): 1, ('d', 'e'): Fraction(-3, 2)}
        self.assertEqual(reports(rims, flux), (None, Fraction(-1, 2)))
        for malformed in (True, '1/3', float('nan'), None):
            with self.subTest(value=malformed):
                flux['b', 'c'] = malformed
                self.assertEqual(reports(rims, flux), (None, Fraction(-1, 2)))
        flux['b', 'c'] = 1
        self.assertEqual(reports(rims, flux), (0, Fraction(-1, 2)))

    def test_complete_reciprocal_cuts(self):
        camera = source_camera()
        for birth, expected in ((PRIMARY, 9), (HELD, 7)):
            layout = enclosure(camera.sites, camera.gateways, set(camera.edges), birth)
            self.assertEqual(len(layout.rims), expected)
            used = set()
            for region, rim in zip(layout.regions, layout.rims, strict=True):
                # Count from every physical port, including non-enrolled ones.
                outward = {(a, b) for a in region for b in camera.physical_neighbors[a] - region}
                self.assertEqual({e if sign == 1 else e[::-1] for e, sign in rim}, outward)
                self.assertTrue(all(len(camera.physical_neighbors[p]) == 3 for p in region))
                self.assertTrue(used.isdisjoint(outward | {(b, a) for a, b in outward}))
                used.update(outward)


if __name__ == "__main__":
    unittest.main()
