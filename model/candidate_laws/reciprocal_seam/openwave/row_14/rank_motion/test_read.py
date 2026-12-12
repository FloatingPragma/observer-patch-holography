"""Discriminants on the measured comparisons and the scalar certificates."""

import json
from fractions import Fraction
import unittest

from .read import OUT, refresh
from .apparatus import check, D, S, finite, fibre, prices, shapes
from . import tilt
from scipy.sparse.csgraph import connected_components
import numpy as np


class RankMotion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = refresh()
        cls.old = json.loads(OUT.read_bytes())

    def test_sealed_inputs(self):
        for key, value in check().items():
            self.assertEqual(value, self.old[key])
        for p, key in enumerate("NP"):
            self.assertEqual(self.r[key], self.old[key])
            self.assertEqual(self.r[key]["gradient_count"], [88, 69][p])
            self.assertEqual(len(self.r["rim"]), 10)
            costs, _ = prices(p, -3 * p)
            self.assertEqual(np.count_nonzero(costs % S), 0)
            self.assertTrue(all(np.linalg.eigvalsh(h).min() > 0 for h in costs))

    def test_slope_without_minorities(self):
        self.assertEqual(tilt.path_check(), 252)
        for a in [1, 2]:
            for b in [-6, -4, -3, -2, 0]:
                h = finite(1, a, b)
                dz = h[-3:, -3:] - h[:3, :3]
                np.testing.assert_array_equal(
                    12 * dz, np.eye(3, dtype=int) * D * a * (b + 3)
                )
        r = self.r["tilt"]
        self.assertEqual(r["controls"][1]["failed_stages"], [])
        self.assertEqual(r["controls"][4]["failed_stages"], [32])
        self.assertEqual(r["controls"][-1]["final"], [16384, 8192])
        self.assertIn(31, r["controls"][-1]["failed_stages"])
        self.assertLess(r["matrix_margin"], 0.00106)
        self.assertLess(self.r["timing"]["probability_allowance"], 1e-6)

    def test_transfer_and_held_forecast(self):
        for a in self.r["aperture"]:
            self.assertGreater(a["frequency_ratio_x1e9"][0], 10**9)
            for key in "NP":
                s = a[key]
                e = s["exposures"]
                self.assertGreater(sum(s["release_overlap"]), 0.995)
                side = np.array([2 * sum(x["hole"][:5]) - 1 for x in e])
                # A and B fix the next two contrasts by the cosine recurrence.
                self.assertLess(
                    max(abs(side[2:] + side[:-2] - 2 * side[1] / side[0] * side[1:-1])),
                    2e-9,
                )
                self.assertGreater(
                    e[2]["compact_same_filter"][1], 0.91 if key == "N" else 0.98
                )
                self.assertGreater(
                    min(np.subtract(e[0]["rank_means"], e[2]["rank_means"])), 0.75
                )
                for j in e:
                    v = j["profile"]["shells"]
                    self.assertTrue(
                        all(
                            (u > 0) == ((i < 2) == (key == "N"))
                            for i, u in enumerate(v)
                        )
                    )
                    self.assertAlmostEqual(sum(v), float(key == "P"), 8)
                for j in s["integer_controls"]:
                    self.assertLess(j["opposite_ceiling"], 3e-5)
            self.assertLess(
                a["N"]["exposures"][2]["compact_same_filter"][1],
                a["P"]["exposures"][2]["compact_same_filter"][1]
                - self.r["tilt"]["matrix_margin"],
            )

    def test_no_selection_of_parity_partners(self):
        for row in self.r["aperture"]:
            n, p = [row[k]["no_doublet_filter"] for k in "NP"]
            dn, up = n["compact"]["opposite_probability"]
            dp, pp = p["compact"]["opposite_probability"]
            self.assertGreater(dn, 0.89)
            self.assertLess(up + 0.002, dp)
            self.assertLessEqual(pp, 1)
            for key, item in zip("NP", [n, p]):
                self.assertAlmostEqual(
                    sum(row[key]["release_overlap"])
                    + item["compact"]["maximum_extra_amplitude"],
                    1,
                    8,
                )
                self.assertGreater(item["cyclic"]["opposite_probability"][0], 0.11)
            self.assertGreater(
                n["cyclic"]["opposite_probability"][1],
                p["cyclic"]["opposite_probability"][0],
            )

    def test_moving_but_indistinguishable_and_frozen(self):
        np.testing.assert_array_equal(finite(0, 0, 0), finite(1, 0, -3))
        # A connected chain with nonpositive hops has a simple lowest
        # eigenvalue. Reflection forces the positive ground to be even.
        zero = finite(0, 0, 0)
        np.testing.assert_array_equal(zero, zero[::-1, ::-1])
        self.assertLessEqual(np.max(zero - np.diag(np.diag(zero))), 0)
        self.assertEqual(connected_components(zero, directed=False)[0], 1)
        self.assertGreater(np.diff(np.linalg.eigvalsh(zero / D))[0], 1e-10)
        for p in [0, 1]:
            for a in [1, 2]:
                h = finite(p, a, -3 * p)
                # Keeping only compact endpoints removes the sole transport.
                self.assertEqual(np.count_nonzero(h[:3, -3:]), 0)
                self.assertNotEqual(np.count_nonzero(h[:3, 3:6]), 0)
                base, t = fibre(p, a, 0)
                self.assertEqual(np.count_nonzero(t), 0)
                self.assertEqual(base.shape, (3, 3))
        for w in (1, 2):
            b, t = fibre(0, 0, w)
            other = fibre(1, 0, w)
            np.testing.assert_array_equal(b, other[0])
            np.testing.assert_array_equal(t, other[1])
            self.assertGreater(np.count_nonzero(t), 0)

    def test_reversal_and_signed_profile(self):
        for z in self.r["guide"]:
            w = z["width"]
            positions = shapes(w)
            j = np.array(
                [
                    3 * positions.index(g[::-1]) + 2 - i
                    for g in positions
                    for i in range(3)
                ]
            )
            for p, key in enumerate("NP"):
                b, t = fibre(p, z["a2"], w)
                h = b + t + t.T
                np.testing.assert_array_equal(h[np.ix_(j, j)], h)
                u = z[key]["lines"][0]
                self.assertGreater(u["compact_probability"], 0.99)
                self.assertAlmostEqual(sum(u["profile"]["groups"]), p, 8)
                self.assertLess(u["profile"]["signed_moment"] * (1 - 2 * p), 0)
                if not p:
                    self.assertTrue(
                        all(
                            x > 0 if i < 2 else x < 0
                            for i, x in enumerate(u["profile"]["shells"])
                        )
                    )

    def test_independent_trial_certificate(self):
        for z, old in zip(self.r["guide"], self.old["guide"]):
            self.assertEqual(z["inertia_N_over_P_x1e7"], old["inertia_N_over_P_x1e7"])
            self.assertGreater(z["inertia_N_over_P_x1e7"][0], 10**7)
            for p, key in enumerate("NP"):
                b, t = fibre(p, z["a2"], z["width"])
                h = z["curvature_" + key]
                x = h["trial"]["amplitude_upper_x1e12"]
                f = h["trial"]["phase_trial_x1e12"]
                total = 0
                for i in range(len(x)):
                    for j in range(len(x)):
                        total -= (
                            int((b[i, j] if i != j else 0))
                            * x[i]
                            * x[j]
                            * (f[i] - f[j]) ** 2
                        )
                        total -= (
                            2 * int(t[i, j]) * x[i] * x[j] * (f[i] - f[j] + 10**12) ** 2
                        )
                lo, hi = h["second_derivative_x1e22"]
                cap = Fraction(total, D * 10**26)
                self.assertLess(lo, cap)
                self.assertLessEqual(cap, hi)
                self.assertLess(hi - cap, 1)
                self.assertGreater(lo, 0)
                self.assertLess(abs(h["gain_x1e28"][0] - 2 * lo), 3)

    def test_no_rest_inference(self):
        for z in self.r["guide"]:
            for key in "NP":
                h = z[key]
                self.assertLess(h["mass_fit"]["third_squared_miss_x1e36"][1], 0)
                origin = h["lines"][0]["energy_x1e24"]
                for row in h["lines"][1:]:
                    self.assertGreater(row["accepted"], 0.99)
                    self.assertGreater(
                        row["all_lines_gain"], 1e6 * row["gain_x1e24"][1] / 10**24
                    )
                    for shift in (-(10**34), 0, 10**34):
                        lo = (row["energy_x1e24"][0] + shift) - (origin[1] + shift)
                        self.assertLessEqual(abs(lo - row["gain_x1e24"][0]), 1)

    def test_fragment(self):
        for p, key in enumerate("NP"):
            _, r = prices(p, -3 * p)
            g = np.array(self.r[key]["gap_energy_x216"])
            np.testing.assert_array_equal((r[:, 1:9] - r[:, :1]) * 3, g * S)
            if not p:
                self.assertGreater(g.min(), 0)
            else:
                self.assertEqual(g[1, 2], -24)
                self.assertLess(17 + 310 * g[1, 2] / 432, 0)
