"""Check complete fields, fourth placements and pure versus averaged standards."""

import json
import unittest
from fractions import Fraction as F

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_14.recoil_reference import (
    reference as a,
)


class Controls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.g = a.b.support.source()
        cls.m = a.b.support.Meter(cls.g)
        _, (cls.n, cls.p) = a.b.words(cls.data)
        cls.r = json.loads((a.HERE / "result.json").read_bytes())
        cls.weights = []
        for duty in (2, 1):
            w = a.b.clock.weight(duty)
            cls.weights.append([w[k] for k in a.b.clock.KEYS])

    def mean(self, v):
        return [
            F(sum(int(x) * t for x, t in zip(v, w, strict=True)), 18 * self.m.den**2)
            for w in self.weights
        ]

    def test_receipt(self):
        self.assertEqual(self.r, json.loads(json.dumps(a.run())))

    def test_field_calibration(self):
        for j in a.PORTS:
            for t in [a.PILOT, a.X, a.Y]:
                f = a.calibrate(self.m, t, j)
                divergence = np.zeros(80, dtype=object)
                for (x, y), h in zip(sorted(self.g.edges), f, strict=True):
                    divergence[x] += h
                    divergence[y] -= h
                target = np.zeros(80, dtype=object)
                target[list(t)] = self.m.den
                target[j] = -3 * self.m.den
                np.testing.assert_array_equal(divergence, target)
                self.assertEqual(F(f @ f, 18 * self.m.den**2), self.m.work((t, (j,))))
        with self.assertRaises(AssertionError):
            a.calibrate(self.m, (0, 21, 40), 17)

    def test_reference_switch(self):
        old = a.fields(self.m, self.n)
        moved = np.zeros_like(self.p)
        moved[:, [*a.b.clock.PATH[1:], 54]] = self.p[:, list(a.b.clock.PATH)]
        for j in a.PORTS:
            comp = a.b.charge((), (j,))
            actual = a.fields(self.m, self.p + comp)
            later = a.fields(self.m, moved + comp)
            x, y = (a.calibrate(self.m, t, j) for t in (a.X, a.Y))
            for row in self.r["positive_minus_neutral"]:
                k = row["weight_X_16"]
                base = k * x + (16 - k) * y
                z = 16 * actual - base
                work = self.mean((z * z - 256 * old * old).sum(axis=1))
                self.assertEqual([a.scale(v / 256) for v in work], row["gaps_x1e9"][1:])
                delta = (16 * later - base) - z
                motion = self.mean((delta * delta).sum(axis=1))
                self.assertEqual(
                    [a.scale(v / 256) for v in motion], self.r["positive_shift_x1e9"]
                )
                if 0 < k < 16:
                    # Squaring the mean displacement omits a measured variance.
                    self.assertGreater(k * (16 - k) * ((x - y) @ (x - y)), 0)

    def test_end_contrast(self):
        bases = [np.zeros(80, dtype=int), a.loose(a.PILOT), a.loose(a.X)]
        for k in (0, 1):
            q = a.b.clock.records(k)[:, :10]
            for origin in bases[1:] if k else bases[:1]:
                work = []
                for first in [(7, 6, 9), (7, 4, 8)]:
                    for last in [(38, 77, 57), (37, 78, 79)]:
                        sites = first + (11, 10, 36, 39) + last
                        y = q @ np.eye(80, dtype=int)[list(sites)] - origin
                        f = a.fields(self.m, y)
                        work.append((f * f).sum(axis=1))
                w, x, y, z = work
                interaction = self.mean(z - x - y + w)
                self.assertEqual(
                    list(map(a.scale, interaction)), self.r["end_effects_N_P_x1e9"][k]
                )
                self.assertTrue(all(v < 0 for v in interaction))
