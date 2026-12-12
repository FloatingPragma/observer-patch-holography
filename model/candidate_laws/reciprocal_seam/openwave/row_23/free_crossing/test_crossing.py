"""Separate checks on the short measurement, signed support and controls."""

import cmath
import copy
import json
from fractions import Fraction as Q
from math import acos, sin, cos, pi
import unittest
from . import compare as c


class Crossing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = {k: p.read_bytes() for k, p in c.INPUTS.items()}
        cls.material = {k: json.loads(v) for k, v in cls.raw.items()}
        cls.receipt = c.audit(cls.material, cls.raw)

    def test_receipt(self):
        self.assertEqual(
            json.loads((c.HERE / "result.json").read_bytes()),
            json.loads(json.dumps(self.receipt)),
        )
        self.assertEqual(self.receipt["summary"]["phase_checks"], 128)
        self.assertEqual(self.receipt["summary"]["phase_held_after_two"], 96)
        self.assertEqual(self.receipt["contacts"], 13)
        self.assertEqual(self.receipt["writers"], 14)
        self.assertLess(
            self.receipt["summary"]["remote_fraction_upper"]["free_band"], 0.000013
        )

    def test_sharp_and_phase(self):
        # Recover the sign and strength from the two ordered charge reports
        # and rim incidences alone. Direct trigonometric formula, no recurrence.
        reg = {tuple(row[:2]): row for row in self.material["pairs"]}
        data = {tuple(x["faces"]): x for x in self.material["phases"]["records"]}
        angle = acos(11 / 18)
        for r in self.receipt["comparisons"]:
            key = tuple(r["faces"])
            row = reg[key]
            obs = data[key]
            i = [tuple(k["owners"]) for k in obs["controls"]].index(r["writer"])
            label = 1 << (len(obs["controls"]) - 1 - i)
            A = Q(obs["X"] * obs["X_other"][label], row[2] * obs["N"])
            self.assertEqual(-A / 9, Q(r["stationary"]))
            self.assertEqual(-2 * A * Q(7, 18) / 9, Q(r["price1"]))
            for n, p in r["angles"].items():
                t = int(n)
                prediction = float(A) * (t - sin(t * angle) / sin(angle)) / 54
                self.assertLess(
                    abs(cmath.exp(1j * p) - cmath.exp(1j * prediction)), 1e-9
                )
                if t == 1:
                    self.assertGreater(abs(float(A) / 5400 - p), 0.00011)
        for b in self.receipt["schedule"]:
            q = float(Q(b["q"]))

            def curve(t):
                return 1 - cos((t + 0.5) * angle) / cos(angle / 2)

            self.assertAlmostEqual(
                sum(curve(t) * q**t for t in range(17)) * (1 - q), b["finite"]
            )
            self.assertAlmostEqual(
                sum(curve(t + 1) * q**t for t in range(120)) * (1 - q), b["one_late"]
            )
            self.assertGreater(b["one_late"], 0.5)

    def test_extra_pole(self):
        self.assertGreater(c.planted(), 0.0036)
        response = {
            n: 0.02 * (0.99 * c.profile(n, Q(11, 18)) + 0.01 * c.profile(n, Q(9, 10)))
            for n in (2, 3, 9)
        }
        self.assertGreater(c.spectral(response, 1)[1] / 0.74, 0.01)
        changed = copy.deepcopy(self.material)
        # Leave the field records intact. A planted phase corruption in a
        # single component must fail the independent prediction.
        changed["phases"]["records"][0]["contrasts"]["9"][1][1] += 10**5
        with self.assertRaises(AssertionError):
            c.audit(changed, self.raw)

    def test_signed_invisible(self):
        # Signed line weights annihilate low-order response polynomials.
        # Exact evaluation on a smaller example of the general argument.
        from math import comb

        d = 17

        def invisible(n):
            return sum(
                (-1) ** j * comb(d, j) * c.profile(n, Q(1, 2) + Q(j, 4 * d))
                for j in range(d + 1)
            )

        self.assertTrue(all(invisible(n) == 0 for n in range(2, d + 2)))
        self.assertNotEqual(invisible(d + 2), 0)

    def test_phase_alias(self):
        # A free relative turn per step differing by 2*pi is not resolvable.
        self.assertLess(c.distance(-0.5, -0.5 + 2 * pi), 1e-12)
