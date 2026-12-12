"""Exact signed tests of the two measurements and full replay."""

import json
import unittest

import sympy as sp

from . import measure


class SourceTest(unittest.TestCase):
    def test_replay(self):
        expected = json.loads((measure.HERE / "readings.json").read_bytes())
        self.assertEqual(measure.run(), expected)

    def test_non_diagonal(self):
        # Rotate the shape principal axes and retain every mixed curvature term.
        s = sp.sqrt(3)
        rays = [
            sp.Matrix(v) for v in [(1, 0), (-sp.S.Half, s / 2), (-sp.S.Half, -s / 2)]
        ]
        a, b, c, d, e, z = sp.symbols("a b c d e z")
        B = sp.Matrix([[a, b], [b, c]])
        rates = [(v.T * B * v)[0] for v in rays]
        det = (sum(rates) ** 2 - 2 * sum(x**2 for x in rates)) / 3
        self.assertEqual(sp.expand(det - B.det()), 0)
        readings = [
            z + r + 2 * v.dot(sp.Matrix([d, e]))
            for v, r in zip(rays, rates, strict=True)
        ]
        mean = sp.expand(sum(readings) / 3)
        self.assertEqual(mean, z + B.trace() / 2)
        self.assertNotEqual(sp.expand(sum(readings[1:]) / 2), mean)

    def test_tidal_ambiguity(self):
        panel = measure.controls()
        a, b = (
            panel["unit_positive_curvature"],
            panel["product_of_two_unit_curvature_spaces"],
        )
        self.assertEqual(a["shape"], b["shape"])
        self.assertNotEqual(a["normal_beam"], b["normal_beam"])
        self.assertNotEqual(a["inferred_lambda"], b["inferred_lambda"])

    def test_static_mass_cancels(self):
        # In the static metric with q²=U²=f use arbitrary mass and vacuum term.
        r, M, L = sp.symbols("r M L", positive=True)
        f = 1 - 2 * M / r - L * r**2 / 3
        z = f.diff(r, 2) / 2
        p = -f.diff(r) / (2 * r)
        shape = f / r**2
        inferred = 3 / r**2 - 3 * shape + 2 * (z + p)
        self.assertEqual(sp.simplify(inferred - L), 0)
        self.assertNotEqual(sp.simplify(inferred - 2 * (z + p) - L), 0)


if __name__ == "__main__":
    unittest.main()
