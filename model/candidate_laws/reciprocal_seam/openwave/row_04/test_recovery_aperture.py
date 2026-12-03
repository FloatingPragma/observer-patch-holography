import unittest

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_04.recovery_aperture import RegisterChart


class RegisterSupport(unittest.TestCase):
    def setUp(self):
        # Two hexagons share a seam. A third arm has a nonzero charge current and zero curl.
        rims = [(0, 1, 2, 3, 4, 5), (0, 1, 6, 7, 8, 9)]
        edges = {tuple(sorted((a, b))) for face in rims for a, b in zip(face, face[1:] + face[:1])}
        edges.update({(9, 10), (10, 11)})
        self.chart = RegisterChart({"sites": [(p, 0) for p in range(12)],
                                    "gateways": [[a, b, 0] for a, b in sorted(edges)]})

    def test_exact_first_ticks_match_native_update(self):
        chart = self.chart
        for path in ((2, 1), (2, 1, 6), (0, 1), (10, 9), (11, 10, 9)):
            with self.subTest(path=path):
                initial = dict.fromkeys(zip(path, path[1:]), 3)
                field = ElectricField(chart.edges, initial, faces=chart.faces)
                links, faces = {}, {}
                for tick in range(9):
                    for edge in chart.edges:
                        if field.read(*edge):
                            links.setdefault(edge, tick)
                    for i, face in enumerate(chart.faces):
                        if field._magnetic[face]:
                            faces.setdefault(i, tick)
                    field.step()
                self.assertEqual((links, faces), chart.first_difference(path))

    def test_symmetric_releases_cancel_on_the_shared_register(self):
        links, faces = self.chart.first_difference((2, 1, 6))
        self.assertEqual(set(faces), {0, 1})
        self.assertNotIn((0, 1), links)
        self.assertNotIn((9, 10), links)

    def test_rejects_missing_and_refused_path(self):
        with self.assertRaises(ValueError):
            self.chart.first_difference((2, 10))
        camera = {"sites": [(0, 0), (1, 1)], "gateways": [[0, 1, None]]}
        with self.assertRaises(ValueError):
            RegisterChart(camera).first_difference((0, 1))
