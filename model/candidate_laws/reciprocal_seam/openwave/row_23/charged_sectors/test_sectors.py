"""Negative controls, integer sector identities and verifiable weak response."""

import json
import unittest

from . import read
from .operator import Domain, fields
from .certificate import certify, witness, squared_error, EPS
from fractions import Fraction as F


class TestSectors(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(read.OUT.read_bytes())
        cls.limits = {k: certify(k == "both") for k in ("colour", "both")}

    def test_price_and_pulse(self):
        for k, lim in self.limits.items():
            read.gains(self.data[k], lim, k)
            self.assertAlmostEqual(
                read.clock(self.data[k]["beat"], lim["gap"]), lim["gap"][0], 6
            )

    def test_dark(self):
        for k, lim in self.limits.items():
            flat = dict(self.data[k]["beat"], signed_work_x1e11=[0] * 4)
            with self.assertRaises(AssertionError):
                read.clock(flat, lim["gap"])

    def test_first_line_not_half(self):
        a, b = self.limits["colour"], self.limits["both"]
        self.assertLess(b["gap"][1], a["gap"][0])
        self.assertLess(a["half"][1], b["half"][0])
        self.assertLess(b["first_fraction"][1], 0.31)
        self.assertGreater(a["first_fraction"][0], 0.997)

    def test_bad_line(self):
        dom, e, (g, _) = witness(True)
        g[dom.initial] += 10**6
        empty = [0] * len(g)
        self.assertGreater(squared_error(dom, e[0], g, empty, F(0), empty), EPS**2)

    def test_all_placements(self):
        for mixed in [False, True]:
            dom = Domain(mixed, 44)
            seen = {dom.initial}
            frontier = list(seen)
            while frontier:
                idx = frontier.pop()
                for t in dom.rows[idx][1]:
                    if t in dom.index and dom.index[t] not in seen:
                        seen.add(dom.index[t])
                        frontier.append(dom.index[t])
            self.assertTrue(
                all(i in seen for i, s in enumerate(dom.axis) if abs(s) <= 21)
            )
            for i, (c, lower, j) in enumerate(dom.states):
                row = fields((c, lower, j + 1))[1]
                self.assertEqual(sum(row), dom.axis[i] + 10)
                self.assertEqual(dom.axis[dom.reverse[i]], -dom.axis[i])

    def test_biased_translation_and_reflection(self):
        def exact(n, q, b):
            w, r = divmod(n, 10)
            return sum((q * (w + (k < r)) - b) ** 2 for k in range(10))

        for q in (-3, -1, 1, 3):
            for n in range(-45, 46):
                for b in range(-5, 6):
                    a = exact(n, q, b)
                    self.assertEqual(a, exact(n + 10, q, b + q))
                    self.assertEqual(a, exact(-n, q, -b))
                    self.assertEqual(a, exact(n, -q, -b))

    def test_wrong_price(self):
        data = json.loads(read.OUT.read_bytes())["both"]
        data["position_and_odd_work_x9"][1][3] += 1
        with self.assertRaises(AssertionError):
            read.gains(data, self.limits["both"], "both")

    def test_constant_sensor(self):
        data = json.loads(read.OUT.read_bytes())["colour"]
        data["rate_and_odd_x1e11_and_gain"][0][1:] = [0, 0, 1]
        with self.assertRaises(AssertionError):
            read.gains(data, self.limits["colour"], "colour")
