"""Direct checks on the material words, including the enlarged positive core."""

import gzip
import json
import unittest
from fractions import Fraction as F
from itertools import combinations

import numpy as np

from . import read as r

DATA = json.loads(r.OUT.read_bytes())


class Check(unittest.TestCase):
    def test_signed_control(self):
        # Same inventory. A pair of lowers outside a compact positive core,
        # then a pair inside. Omission of all facing signals gives zero.
        for c, lower, sign in [
            ([3, 4, 5, 6, 7, 8], [2, 9], -1),
            ([0, 1, 2, 9, 10, 11], [5, 6], 1),
        ]:
            w = np.zeros((1, 12), dtype=int)
            w[0, c], w[0, lower] = 1, 5
            q = np.array(r.CHARGE_THIRDS)[w]
            v = r.cuts(w, q, [1], "load")
            self.assertGreater(sign * v["second"], 0)
            self.assertLess(sign * v["enclosed"][1], 0)
            self.assertEqual(v, r.cuts(w[:, ::-1], q[:, ::-1], [1], "load"))
            self.assertAlmostEqual(sum(v["signed_at_distance_over_n"]), 0.0)
            dark = r.cuts(w, np.zeros_like(q), [1], "load")
            self.assertEqual((dark["second"], dark["cosine"]), (0.0, [0.0, 0.0]))

    def test_intrinsic_centres(self):
        # 6C and 6L are integers. Dipole in thirds = 6C-6L.
        raw = gzip.decompress((r.ff.HERE / "neutral-ray.i64.gz").read_bytes())
        z = np.frombuffer(raw, dtype="<i8").astype(object).reshape(-1, 5)
        w = np.array(r.ff.placements(12, 6, 2, 0))
        q = np.array(r.CHARGE_THIRDS)[w]
        c = (w == 1) @ r.X
        lower = 3 * ((w == 5) @ r.X)
        np.testing.assert_array_equal(q @ r.X, c - lower)

        def m(u, x):
            return (q * (6 * x[None, :] - u[:, None]) ** 2).sum(axis=1)

        best = m(c, r.X)
        np.testing.assert_array_equal(best, m(c + 90, r.X + 15))
        np.testing.assert_array_equal(best, m(66 - c, 11 - r.X))
        np.testing.assert_array_equal(m(lower, r.X) - best, 12 * (c - lower) ** 2)
        base = (z * z * r.METRIC).sum(axis=1)
        p, d = r.tag()
        joint = ((z @ p.T) * z * r.METRIC).sum(axis=1) * np.array(
            [r.joint.association(b, 2) for b in w]
        )
        self.assertEqual(
            F(sum(joint), sum(base) * d),
            F(
                json.loads((r.ff.HERE / "native-rays.json").read_bytes())["sources"][
                    "neutral"
                ]["joint_probability"]
            ),
        )
        for name, weights in [("all", base), ("joint", joint)]:
            answer = F(weights @ best, 108 * sum(weights))
            self.assertEqual(
                answer,
                F(DATA["neutral"]["apertures"]["colours"][name]["second_moment"]),
            )
            self.assertGreater(answer, 1)
        # Trace distance bound on every pointer through 1,000 exchange units.
        err = F(
            json.loads((r.ff.HERE / "native-rays.json").read_bytes())["sources"][
                "neutral"
            ]["subthreshold_persistence"]["own_meter_exposure"]["1000"][
                "uniform_event_error_at_most"
            ]
        )
        self.assertLess(err, F(28, 10**9))
        self.assertGreater(F(joint @ best, 108 * d * sum(base)), 484 * err)
        self.assertGreater(F(base @ best, 108 * sum(base)), 484 * err)

    def test_direct_lift(self):
        # Enumerate every spectator placement. In a constant direction the
        # upper and a vacancy exchange with exactly the same electric action.
        src = DATA["charged"]
        raw = gzip.decompress((r.ff.HERE / "charged-ray.i64.gz").read_bytes())
        z = np.frombuffer(raw, dtype="<i8").astype(object).reshape(-1, 5)
        old = {w: i for i, w in enumerate(r.ff.placements(12, 6, 1, 0))}
        words = []
        source = []
        for c in combinations(range(12), 6):
            for lower in sorted(set(range(12)) - set(c)):
                for u in sorted(set(range(12)) - set(c) - {lower}):
                    word = tuple(
                        1 if j in c else 5 if j == lower else 4 if j == u else 0
                        for j in range(12)
                    )
                    words.append(word)
                    source.append(old[tuple(v if v != 4 else 0 for v in word)])
        pos = {w: i for i, w in enumerate(words)}
        np.testing.assert_array_equal(np.bincount(source), np.full(len(z), 5))
        lift = z[source]
        gram = lift * r.METRIC
        denom = (gram * lift).sum()
        f = 0
        w = np.array(words)
        for j in range(11):
            swaps = [pos[(*a[:j], a[j + 1], a[j], *a[j + 2 :])] for a in words]
            # Every coherent transfer changing the centroid contributes.
            moved = (w[:, j] == 0) != (w[:, j + 1] == 0)
            prod = (gram * lift[swaps]).sum(axis=1)
            f += prod[moved].sum()
            for k, a in enumerate(words):
                b = words[swaps[k]]
                before = tuple(v if v != 4 else 0 for v in a)
                after = tuple(v if v != 4 else 0 for v in b)
                self.assertEqual(
                    after, (*before[:j], before[j + 1], before[j], *before[j + 2 :])
                )
                self.assertEqual(r.CHARGE_THIRDS[a[j]], r.CHARGE_THIRDS[before[j]])
        self.assertEqual(F(f, 2 * denom), F(src["with_upper"]["amplitude"]))
        kick = DATA["neutral"]["load"]["curvature"]
        self.assertGreater(src["load"]["curvature"], kick)
        self.assertLess(src["with_upper"]["curvature"], kick)

    def test_kick(self):
        for setting in ["neutral", "charged"]:
            for which in ["load", "colours"]:
                row = DATA[setting][which]
                n = row["carriers"]
                a = sum(row["link_amplitudes"])
                # Hopping generator -S/2 in the two positions.
                unit = np.exp(1j * np.pi / (2 * n))
                self.assertAlmostEqual(
                    abs(1 - unit) ** 2 * a / 2, row["work_at_half_pi"]
                )
                self.assertAlmostEqual(unit.imag * a / n, row["velocity_at_half_pi"])
                self.assertGreater(row["high_work_fraction_min_ppm"], 720000)


if __name__ == "__main__":
    unittest.main()
