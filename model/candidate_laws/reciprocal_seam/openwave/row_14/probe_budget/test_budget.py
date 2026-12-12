"""Independent bounds and negative controls for the released owner comparison."""

import json
import unittest
from fractions import Fraction as F

from model.candidate_laws.reciprocal_seam.openwave.row_14.probe_budget import (
    read,
    refine,
)


class Price(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.full = refine.run()
        cls.d = cls.full["difference"]

    def test_replay(self):
        self.assertEqual(
            (read.HERE / "tight.json").read_text(),
            json.dumps(self.full, default=str, indent=2) + "\n",
        )
        target = self.d["N7_P9"]
        self.assertGreater(target["nine"][0], F(".08380786"))
        self.assertLess(target["nine"][1], F(".08431441"))
        self.assertGreater(target["all_but_probe"][0], F(".09012907"))
        self.assertLess(target["all_but_probe"][1], F(".09027625"))
        self.assertLess(target["cap"], F(".08370425"))
        self.assertGreater(target["nine_worst_lower"], F(".00010361"))
        self.assertGreater(target["any_blank"][0], F(".01243459"))
        self.assertLess(target["any_blank"][1] - target["any_blank"][0], F(".15"))

    def test_layout_controls(self):
        for name, data in self.d.items():
            self.assertGreater(data["nine"][0], 0)
            if name != "N7_P9":
                self.assertLess(data["nine"][1], F(1, 12))
        self.assertLess(self.d["N7_P7"]["all_but_probe"][1], 0)
        self.assertGreater(self.d["N9_P9"]["all_but_probe"][0], 0)
        base = json.loads((read.HERE / "receipt.json").read_text())["difference"]
        self.assertLess(F(base["N7_P9"]["whole"]), 0)
        self.assertLess(F(base["N7_P7"]["full_radial"]), 0)
        self.assertGreater(F(base["N7_P9"]["half_radial"]), 0)

    def test_unrestricted_and_fixed_inventory(self):
        # Occupied labels are in raw thirds. A lower contribution starts at >= 1/12.
        def changed(q):
            return {0: F(1, 12), 1: 0, -3: F(-1, 12)}[q]

        for s in (0, 1):
            for word in read.assignments(s):
                self.assertEqual(sum(map(changed, word)), 0)
                self.assertEqual(sum(map(changed, word[:9])), F(2 * s - 1, 12))
                self.assertEqual(sum(word), 0)
                self.assertEqual(sum(word[:9]), 3 * s)
                for q in word:
                    self.assertGreaterEqual(F(q * q, 108) + changed(q), 0)
                    self.assertGreaterEqual(F(q * q, 108) + F(q, 36), 0)
                    # Example including a common baseline 1/6 and charge price 1/6.
                    self.assertGreaterEqual(F(1, 6) + F(q, 18), 0)
        self.assertLess(self.d["N7_P9"]["all_but_probe"][1], F(1, 6))

    def test_two_calibrations(self):
        import sympy as sp

        graph = json.loads(
            (read.HERE.parent / "partner_profile/readings.json").read_text()
        )["surveys"]["level1"]
        D, M, _, den = read.meter(graph)
        # Columns hold the three colours, upper and lower. Count a separate
        # sharp calibration for each colour. All controls use the free gradient.
        rows = [[0, 0, 0, 1, 0]]
        self.assertEqual(M * sp.zeros(80, 1), sp.zeros(105, 1))
        for p in (7, 9):
            occupied = [
                i for i in range(80) if i != p and (D.row(i) * D.row(p).T)[0] == -1
            ]
            self.assertEqual(len(occupied), 3)
            q = sp.zeros(80, 1)
            q[p] = -3
            for i in occupied:
                q[i] = 1
            currents = -D.row(p).T
            self.assertEqual(D * currents, q)
            self.assertEqual(M * q, den * currents)
            self.assertEqual(currents.dot(currents) / 18, sp.Rational(1, 6))
            self.assertEqual(currents.dot(currents) / 36, sp.Rational(1, 12))
            rows.extend(
                [[int(i == j) * 3 for j in range(3)] + [0, 1] for i in range(3)]
            )
        self.assertEqual(
            sp.Matrix(rows).nullspace(), [sp.Matrix([-sp.Rational(1, 3)] * 3 + [0, 1])]
        )
        self.assertGreater(self.d["N7_P9"]["nine"][0] - F(1, 12), F(".00047453"))

    def test_direct_ledger(self):
        from hashlib import sha256
        from types import SimpleNamespace

        import numpy as np

        from math import lcm
        from model.candidate_laws.reciprocal_seam.openwave.row_14.sealed_transfer.measure import (
            chart,
            replay,
            release,
        )

        root = read.ROW13.parents[1]
        runs = root / "runs"
        meta = json.loads((runs / "manifest.json").read_text())
        sphere = runs / next(r["archive"] for r in meta["runs"] if r["level"] == 1)
        saved = json.loads((release.HERE / "readings.json").read_text())
        self.assertEqual(
            sha256(sphere.read_bytes()).hexdigest(), saved["sphere_sha256"]
        )
        chart_data = json.loads(
            (read.HERE.parent / "paired_work/full.json").read_text()
        )["chart"]
        g, c, T = chart(sphere, chart_data)
        meter = release.Meter(g)
        opening = np.zeros(80, dtype=object)
        opening[list(release.TIPS)] = 1
        opening[[0, 9]] = -3
        station = SimpleNamespace(
            q=opening, graph=g, base=(opening @ meter.exact @ c.D) * F(1, meter.den)
        )
        word = json.loads((release.HERE / "word.json").read_text())
        raw = json.loads(
            (release.HERE.parent / "gradient_release/impulses.json").read_text()
        )
        response = replay(
            c,
            station,
            release.opening_tree(g),
            np.array(raw["impulses"]) @ c.C.T,
            np.array(word["post"]) @ c.C.T,
        )
        # Clear the common denominator before applying all 324 charge words.
        scale = lcm(*(F(x).denominator for matrix in response for x in matrix.flat))
        a, e, b, h = [
            np.array([int(x * scale) for x in m.flat], dtype=object).reshape(m.shape)
            for m in response
        ]
        corners = [int(6 * x) for x in c.area]
        factor = 3 * lcm(*corners)
        for observation, row in zip(
            saved["outcomes"], self.full["readings"], strict=True
        ):
            q = np.array(list(read.assignments(observation["charge"])), dtype=object)
            sites = observation["layout"]
            expected = np.zeros((81, 80), dtype=object)
            expected[:, sites] = q
            inputs = expected[:, release.END]
            E, B = a + inputs @ e, b + inputs @ h
            den = scale
            arm = list(map(list, q)).index(row["witness"]["word"])
            for turn in (0, 1):
                if turn:
                    B = factor * B - (E @ c.C) * np.array(
                        [2 * factor // u for u in corners], dtype=object
                    )
                    E = factor * E + (B // 3) @ c.C.T
                    den *= factor
                self.assertTrue(np.array_equal(E @ c.D.T, den * expected))
                terms = (
                    ((6 * E - B @ c.C.T) ** 2) @ abs(c.D.T)
                    + 9 * (B**2 @ T.T)
                    + (B @ T.T) ** 2
                )
                shares = terms * F(1, 72 * 18 * den**2)
                self.assertEqual(shares.sum() / 81, F(observation["released_work"]))
                for name, value in [
                    ("nine", shares[:, sites[:-1]].sum() / 81),
                    ("all_but_probe", (shares.sum() - shares[:, sites[-1]].sum()) / 81),
                ]:
                    self.assertLessEqual(row[name][0], value)
                    self.assertLessEqual(value, row[name][1])
                self.assertLessEqual(
                    shares[arm, row["witness"]["owner"]], row["cap_upper"]
                )
