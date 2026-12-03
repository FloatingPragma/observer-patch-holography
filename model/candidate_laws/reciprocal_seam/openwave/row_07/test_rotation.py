"""Controls for signed face charts and clock-matched cyclic stock transport."""

import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_04.local_visibility import aperture
from model.candidate_laws.reciprocal_seam.openwave.row_07.exchange_routes import RING, prepare
from model.candidate_laws.reciprocal_seam.openwave.row_07.rotation import camera_symmetry, circuit, cyclic_word, path_ports, readings, rim_chart, signed_action


class RotationTests(unittest.TestCase):
    def test_triangle_orientation_is_carried_by_a_recharted_face(self):
        edges = ((0, 1), (0, 2), (1, 2))
        mapping = [2, 1, 0]
        np.testing.assert_array_equal(signed_action(edges, mapping),
                                      [[0, 0, -1], [0, -1, 0], [-1, 0, 0]])
        np.testing.assert_array_equal(signed_action(((0, 1, 2),), mapping), [[-1]])

    def test_whole_camera_excludes_each_isolated_face_rotation(self):
        chart = aperture()
        self.assertEqual(len(camera_symmetry(chart)), 5)
        instruments = rim_chart(chart)
        self.assertEqual(instruments["advance_one_site"]["magnetic_orientation_sign"], 1)
        self.assertEqual(instruments["reverse_orientation"]["magnetic_orientation_sign"], -1)

    def test_all_cuts_permute_the_same_sites(self):
        for cut in range(6):
            origins = dict(zip(RING, range(6), strict=True))
            for p, q in cyclic_word(RING, cut):
                origins[p], origins[q] = origins[q], origins[p]
            self.assertEqual([origins[p] for p in RING], [5, 0, 1, 2, 3, 4])

    def test_identical_material_circuits_write_different_closed_flux(self):
        chart = aperture()
        stocks, field = prepare(chart)
        fixed_stocks, fixed = circuit(chart, stocks, field, (0,)*6, ticks=0)
        moving_stocks, moving = circuit(chart, stocks, field, range(6), ticks=0)
        self.assertEqual(fixed_stocks, moving_stocks)
        self.assertEqual(readings(chart, fixed, field)["neutral_path_ports"], path_ports(1))
        panel = readings(chart, moving, field)
        self.assertEqual(panel["electric_along_rim_thirds"], ["6"] * 6)
        self.assertEqual(panel["neutral_path_ports"], {"bright": "1/2", "dark": "1/2"})
        moving.step()
        field.step()
        self.assertEqual(abs(int(readings(chart, moving, field)["magnetic_on_oriented_face"])), 12)

    def test_clock_matched_neutral_control_keeps_every_record(self):
        chart = aperture()
        stocks, field = prepare(chart, (4, 4))
        _, after = circuit(chart, stocks, field, range(6), ticks=1)
        for _ in range(30):
            field.step()
        self.assertEqual(readings(chart, after, field)["sharp_field_overlap"], 1)
        self.assertEqual(path_ports(1, -1), {"bright": "0", "dark": "1"})


if __name__ == "__main__":
    unittest.main()
