from fractions import Fraction as F
import json
import unittest

import sympy as sp

from . import audit


class Pencils(unittest.TestCase):
    def test_records(self):
        report = audit.run()
        self.assertEqual(report, json.loads((audit.HERE / "records.json").read_bytes()))
        equal = [
            p
            for p in report["replay"]["optical_triangles"]
            if F(p["squared_area_ratio"]) == 1
        ]
        self.assertEqual(len(equal), 1)
        self.assertEqual(equal[0]["to_owners"], [15, 35, 75])

    def test_concavity(self):
        # Trace Riccati and r'/r = tr(B)/2 for symmetric B.
        a, b, d, z = sp.symbols("a b d z")
        derivative = -(a * a + d * d + 2 * b * b) - z
        self.assertEqual(
            sp.expand(
                derivative / 2
                + (a + d) ** 2 / 4
                + ((a - d) ** 2 + 4 * b * b) / 4
                + z / 2
            ),
            0,
        )

    def test_product(self):
        # Einstein product control. The two normal directions have s=0.
        t, s = sp.symbols("t s", real=True)
        J = sp.diag(sp.cosh(s * t), sp.cos(s * t))
        tidal = sp.diag(-(s**2), s**2)
        self.assertEqual(J.diff(t, 2) + tidal * J, sp.zeros(2))
        self.assertEqual(J.subs(s, 0), sp.eye(2))
        self.assertEqual(audit.product_bounds(F(0)), (1, 1))
        lower, upper = audit.product_bounds(F(4, 5))
        self.assertLess(lower, upper)
        self.assertLess(upper, F(933, 1000))

    def test_mixed_discrete_axes(self):
        # A reciprocal two-dimensional recurrence in non-unit calibration.
        H = sp.diag(1, 2)
        data = [sp.eye(2), sp.eye(2)]
        for K in (
            sp.diag(sp.Rational(1, 2), -1),
            sp.Matrix([[0, 1], [1, 0]]),
            sp.diag(0, 1),
        ):
            data.append((2 * sp.eye(2) - H.inv() * K) * data[-1] - data[-2])
        rows = sp.Matrix([audit.skew(data[i], data[i + 1]) for i in range(1, 4)])
        self.assertEqual(rows * sp.Matrix([1, 0, 2]), sp.zeros(3, 1))
        self.assertNotEqual(rows * sp.Matrix([1, 0, 1]), sp.zeros(3, 1))

    def test_twist(self):
        # The skew part defeats the trace inequality even with Ric(k,k)=0.
        t = sp.symbols("t", real=True)
        J = sp.Matrix([[1, t], [0, 1]])
        B = J.diff(t) * J.inv()
        self.assertEqual(J.det(), 1)
        self.assertNotEqual(B, B.T)
        self.assertEqual(B.diff(t) + B * B, sp.zeros(2))


if __name__ == "__main__":
    unittest.main()
