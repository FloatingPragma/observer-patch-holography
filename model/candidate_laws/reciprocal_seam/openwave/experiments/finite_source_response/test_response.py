"""Check the receipt offline using direct Shannon sums and separate analytic controls."""

import json
from fractions import Fraction as Q
from math import fsum, log
import unittest

from .measure import HERE, response


class FiniteComparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        raw = json.loads((HERE / "readings.json").read_bytes())
        cls.panel = raw["panel"]
        cls.lo, cls.hi = map(Q, raw["zero_bracket"])
        cls.groups = {k: {(r["d"], r["shift"]): r["histories"] for r in rows}
                      for k, rows in raw["histograms"].items()}

    def entropy(self, mode, t):
        counts = self.groups[mode]
        probs = [(d + t*s)/(2112 if mode == "coin" else 1056)
                 for (d, s), n in counts.items() for _ in range(n)]
        self.assertEqual(sum(probs), 1)
        self.assertGreaterEqual(min(probs), 0)
        return -fsum(float(p)*log(p) for p in probs if p)

    def test_direct_entropy(self):
        for mode in self.groups:
            baseline = self.entropy(mode, Q(0))
            for word, row in self.panel.items():
                record = row["inside" if mode == "coin" else mode]
                t = Q(word)
                actual = self.entropy(mode, t) - baseline
                self.assertAlmostEqual(float(record["delta_nats"]), actual, places=11)
                self.assertEqual(record["sign"], (actual > 0) - (actual < 0))
                self.assertEqual(response(self.groups[mode], t), record)
                prediction = 0 if mode == "charge" else -2*log(2)*(Q(row["error"]) - Q(25, 66))
                self.assertAlmostEqual(prediction - actual, float(record["relative_entropy"]), places=11)

    def test_maximum_and_bracket(self):
        h = lambda t: self.entropy("inside", t)
        peak = Q(1, 5)
        for i in range(-40, 41):
            t = Q(i, 40)
            if t != peak:
                self.assertLess(h(t), h(peak))
        self.assertGreater(h(self.lo), h(Q(0)))
        self.assertLess(h(self.hi), h(Q(0)))
        self.assertLess(self.hi-self.lo, Q(1, 1000))
        self.assertGreater(h(Q(1, 4)), h(Q(0)))
        self.assertLess(h(Q(1, 2)), h(Q(0)))

    def test_paired_slope(self):
        for t in (Q(1, 4), Q(1, 2)):
            x = (self.entropy("inside", t) - self.entropy("inside", -t))/(2*t)
            self.assertLess(log(2)/66, x)
            self.assertLess(x, log((4-t*t)/(1-t*t))/132)
            self.assertEqual(self.entropy("charge", t), self.entropy("charge", -t))

    def test_reject_invalid_preparation(self):
        with self.assertRaises(ValueError):
            response(self.groups["inside"], Q(6, 5))
