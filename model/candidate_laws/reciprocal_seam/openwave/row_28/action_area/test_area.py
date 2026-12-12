from fractions import Fraction as F
import json
import unittest

import sympy as sp

from . import measure


class Action(unittest.TestCase):
    def test_record(self):
        record = measure.run()
        self.assertEqual(
            record, json.loads((measure.HERE / "record.json").read_bytes())
        )
        self.assertEqual(record["lower_per_owner_in_sqrt3"], "27/28")

    def test_nonuniform_gains(self):
        graph, _, cols, _, _ = measure.geometry(None)
        for p in measure.PATHS:
            _, record = measure.trial(p, graph, cols, [6] * len(cols))
            d = {(i, j): v for i, j, v in record["impulse"]}
            gains = {e: F(k + 1, 123) for k, e in enumerate(sorted(d))}
            angle = -sum(gains.values()) / 2
            reader = tuple(record["reader"])
            response = -sum(
                F(7, j + 1)
                * c.get(reader, 0)
                * sum(c.get(e, 0) * gains[e] * d[e] for e in d)
                for j, c in enumerate(cols)
            )
            j, m = measure.infer(cols, d, angle, reader, response)
            self.assertEqual(m, F(7, j + 1))

    def test_shear(self):
        r = sp.sqrt(3)
        cov = sp.Matrix([[2, -1], [-1, 2]])
        base = sp.Matrix([[1, sp.Rational(1, 2)], [0, r / 2]])
        for a in (0, 1, -1):
            mid = sp.Matrix([[1, a], [0, 1]]) * base / 2
            gram = mid.T * mid / (r / 4)
            self.assertEqual(gram.det(), sp.Rational(1, 4))
            self.assertEqual(sp.simplify((gram * cov).trace() - r), r * a * a / 2)

    def test_margin(self):
        delta = F(3, 400)
        limit = F(27, 28) * (1 - delta) / (1 + delta) ** 2
        self.assertGreater(3 * limit**2, F("1.6309682414") ** 2)
