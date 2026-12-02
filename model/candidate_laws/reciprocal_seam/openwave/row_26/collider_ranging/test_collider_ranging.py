import copy
from fractions import Fraction
import gzip
import unittest

from tools.strict_json import loads
from model.candidate_laws.reciprocal_seam.openwave.row_26.collider_ranging import measure as m


class RangingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = loads(gzip.decompress(m.OBSERVATIONS.read_bytes()).decode())

    def test_exact_interval_feasibility_and_tolerance(self):
        quadratic = [(k*k, k*k) for k in range(5)]
        self.assertEqual(m.relaxation(quadratic, 1), 2)
        self.assertEqual(m.relaxation(quadratic, 2), 0)
        single_outlier = [(0, 0), (0, 0), (1, 1), (0, 0), (0, 0)]
        self.assertEqual(m.relaxation(single_outlier, 1), Fraction(1, 2))
        for degree in (1, 2, 3):
            extended = [(a-1, b+1) for a,b in single_outlier]
            self.assertEqual(m.relaxation(extended, degree), 0)

    def test_global_name_exchange_and_fifth_harmonic_fold(self):
        near = [(2*m.SCALE, 2*m.SCALE+1)] * 5
        tracks = list(m.labels(near))
        self.assertEqual(len(tracks), 16)
        for track in tracks:
            for d in (1, 2, 3):
                self.assertEqual(m.relaxation(track, d), m.relaxation([m.reflected(v) for v in track], d))
        broad = m.fifth_ratio((0, 10*m.SCALE))
        self.assertLessEqual(broad[0], -1.25)
        self.assertGreaterEqual(broad[1], 5)

    def test_held_fifth_separates_changed_drives(self):
        for drive, feasible in (("released", False), ("affine", True), ("quadratic", True)):
            outcomes, retained, _ = m.compare_case(self.data["trials"][drive][0])
            self.assertEqual(outcomes[2][0] > 0, feasible)
            self.assertEqual(retained > 0, feasible)

    def test_rejects_malformed_pointers_and_spurious_clock_origin(self):
        case = copy.deepcopy(self.data["trials"]["released"][0])
        case["frames"][0]["counts"][0][0] = False
        with self.assertRaisesRegex(ValueError, "four-block"):
            m.compare_case(case)
        data = copy.deepcopy(self.data)
        data["routeBooks"]["l202"]["rows"][0]["arrival"] += 1
        with self.assertRaisesRegex(ValueError, "acquisition clock"):
            m.read(data)


if __name__ == "__main__":
    unittest.main()
