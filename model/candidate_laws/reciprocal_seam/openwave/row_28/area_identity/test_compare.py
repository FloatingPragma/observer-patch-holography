"""Independent controls for the conditioned comparison."""

from fractions import Fraction as F
import json
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.area_identity import (
    compare as c,
)


def exact(pairs):
    return [dict(centre="A", corners=s, low=q, high=q) for s, q in pairs]


class TestArea(unittest.TestCase):
    def test_flux_constraint(self):
        w = np.array([1.0, 2.0, 10.0])
        u = np.array([2.0, 1.0, -3.0])
        raw = w @ (u * u)
        ref = c.conditioned(w, u)
        self.assertLess(ref, raw)
        self.assertAlmostEqual(ref, c.conditioned(w, u + 17))
        # Solve for the multiplier with no null-space projection.
        K = np.block(
            [[np.diag(1 / w), np.ones((3, 1))], [np.ones((1, 3)), np.zeros((1, 1))]]
        )
        d = np.linalg.solve(K, np.r_[u, 0])[:-1]
        self.assertAlmostEqual(sum(d), 0)
        self.assertAlmostEqual(u @ d, ref)
        self.assertEqual(c.conditioned(w, np.ones(3)), 0)

    def test_distinct_geometries(self):
        proper = exact([(2880, 500000), (2340, 625000), (1680, 750000)])
        optical = exact([(3072, 750000), (1280, 1000000), (576, 1200000)])
        for data, mode, other, expected in (
            (proper, "proper", "optical", 1),
            (optical, "optical", "proper", F(15, 4)),
        ):
            second = [
                dict(r, centre="B", low=2 * r["low"], high=2 * r["high"]) for r in data
            ]
            self.assertEqual(c.interval(data + second, mode, 0), (expected, expected))
            self.assertIsNone(c.interval(data, other, 0))
            self.assertIsNone(c.interval(data, mode, 0, 0))
            self.assertEqual(c.margin(data + second, mode), 0)
        flat = exact([(1000, 300000), (2000, 300000)])
        self.assertEqual(c.interval(flat, "proper", 0), (0, 0))
        self.assertEqual(c.interval(flat, "optical", 0), (0, 0))
        self.assertIsNone(c.interval(flat, "proper", 0, F(c.CORNERS, 2000)))

    def test_pair_and_receipt(self):
        data = json.loads(c.OUT.read_bytes())
        for name, rows in data["readings"].items():
            self.assertEqual(len(rows), 18)
            self.assertEqual(c.compare(rows), data["extra_error_ppm"][name])
            self.assertTrue(all(r["low"] > 0 and r["high"] > r["low"] for r in rows))
        raw = data["readings"]["L3_registered"]
        first, last = [
            r for r in raw if r["centre"] == "generic_1" and r["nominal"] in (0.5, 0.7)
        ]
        self.assertEqual((first["corners"], first["low"]), (1938, 735480))
        self.assertEqual((last["corners"], last["high"]), (2788, 550092))
        self.assertGreater(
            first["corners"] * (95 * first["low"]) ** 2,
            last["corners"] * (105 * last["high"]) ** 2,
        )
        self.assertIsNone(c.interval([first, last], "optical", 50000))

    def test_fixed_minimum_without_search(self):
        data = json.loads(c.OUT.read_bytes())
        rows = data["readings"]["L3_registered"]

        # Compute exact common gain intervals directly, one for each row.
        def feasible(ppm):
            for centre in {r["centre"] for r in rows}:
                selected = [r for r in rows if r["centre"] == centre]
                intervals = [
                    (
                        F((r["low"] * (c.DIV - ppm)) ** 2, c.CORNERS - r["corners"]),
                        F((r["high"] * (c.DIV + ppm)) ** 2, c.CORNERS - r["corners"]),
                    )
                    for r in selected
                ]
                if max(a for a, _ in intervals) > min(b for _, b in intervals):
                    return False
            return True

        self.assertFalse(feasible(40887))
        self.assertTrue(feasible(40888))


if __name__ == "__main__":
    unittest.main()
