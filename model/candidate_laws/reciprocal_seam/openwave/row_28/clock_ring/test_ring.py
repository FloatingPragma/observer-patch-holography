"""Independent geometric constructions and instrumental controls."""

from itertools import combinations
import json
from math import asinh, cosh, pi, sinh, sqrt
import unittest
import numpy as np
from scipy.optimize import brentq
from model.candidate_laws.reciprocal_seam.openwave.row_28.clock_ring import (
    geometry as g,
    measure as m,
)


class TestRing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.log = json.loads((m.HERE / "readings.json").read_text())
        cls.time = np.array(cls.log["signal_times"])
        cls.ratio = 2 * np.cos(pi / 5)
        cls.k = brentq(lambda z: sinh(1.5 * z) / sinh(z) - cls.ratio, 0.3, 1)

    def test_full_record(self):
        raw, hands = m.run()
        self.assertEqual(json.loads(json.dumps(raw)), self.log)
        self.assertEqual(hands, json.loads((m.HERE / "hands.json").read_text()))
        self.assertEqual(g.run(), json.loads((m.HERE / "geometry.json").read_text()))

    def test_forecast_two_other_times(self):
        # Euclidean transverse triangle and the empirical distance from
        # the pole to the first three. Never use the last two pole times.
        k = self.k
        a = sinh(self.time[0, 1] * k / 2)
        phi = np.arange(5) * 2 * pi / 5
        ring = (a / (2 * np.sin(pi / 5))) * np.c_[np.cos(phi), np.sin(phi), np.zeros(5)]
        mat = ring[:3, :2]
        d = np.sinh(self.time[5, :3] * k / 2)
        xy = np.linalg.solve(2 * (mat[1:] - mat[0]), d[0] ** 2 - d[1:] ** 2)
        z = sqrt(d[0] ** 2 - np.sum((mat[0] - xy) ** 2))
        pts = np.vstack([ring, [*xy, z]])
        ctr = np.linalg.lstsq(
            2 * (pts[1:] - pts[0]),
            (pts[1:] ** 2).sum(1) - (pts[0] ** 2).sum(),
            rcond=None,
        )[0]
        radius = np.linalg.norm(pts[0] - ctr)
        self.assertAlmostEqual(k / sqrt(1 + 4 * radius**2), 0.38512967753)
        for i, j in combinations(range(6), 2):
            self.assertAlmostEqual(
                2 * asinh(np.linalg.norm(pts[i] - pts[j])) / k, self.time[i, j]
            )
        frame = (pts - ctr) / radius
        np.testing.assert_allclose(frame.T @ frame, 2 * np.eye(3), rtol=0, atol=1e-12)

    def test_asymmetric_placement(self):
        # The placement giving a direct reading at t=1 instead of 2
        # cannot be on the same shell at the inferred rate.
        d = self.time[:6, :6].copy()
        d[4, 5] = d[5, 4] = 1
        G = np.cosh(self.k * d)
        self.assertLess(np.linalg.eigvalsh(G)[1], -0.01)
        self.assertGreater(np.linalg.eigvalsh(G)[-2], 0.01)

    def test_mark_and_reversal(self):
        for (u, v), trace in self.log["forward_minus_parked_1e8"].items():
            t = self.time[int(u), int(v)]
            self.assertEqual(m.pulse_time(trace, 20000), t)
            self.assertEqual(m.pulse_time([-v for v in trace], 5000), t)
            self.assertIsNone(m.pulse_time([a - a for a in trace], 5000))
        self.assertIsNone(
            m.pulse_time(self.log["forward_minus_parked_1e8"]["36"], 10**8)
        )

    def test_hand_control(self):
        hands = json.loads((m.HERE / "hands.json").read_text())
        hands["01"][0] = hands["02"][0]
        with self.assertRaises(AssertionError):
            m.read_clock(hands, self.time.tolist())

    def test_all_integer_exclusion(self):
        k = self.k
        c = sinh(k) ** 2 / (1 - 1 / sqrt(5))
        dots = [1 - sinh(k * t / 2) ** 2 / c for t in range(1, 5)]
        self.assertLess(dots[3], -1)
        for j in range(7):
            self.assertGreater(abs(j * dots[0] ** 2 + (6 - j) / 5 - 2), 0.23)

    def test_high_rate(self):
        # One diagonal in Ptolemy exceeds the product bound.
        self.assertGreater(
            sinh(0.63 * 2.9975 / 2) / sinh(0.63 * 2.0025 / 2), self.ratio
        )
        self.assertGreater(cosh(0.63 * 2), 1)
