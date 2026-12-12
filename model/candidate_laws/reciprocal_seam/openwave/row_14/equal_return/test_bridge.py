"""Independent seam-square and intervention checks."""

import json
import unittest
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_14.equal_return import (
    bridge as b,
)


class TestBridge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g, cls.m = b.clock.input_sphere()
        cls.samples = b.words(b.support.source()[0])

    def test_receipt(self):
        self.assertEqual(
            json.dumps(b.run(), indent=2) + "\n", (b.HERE / "result.json").read_text()
        )

    def fields(self, z):
        edges = sorted(tuple(sorted(e)) for e in self.g.edges)
        a, c = np.array(edges).T
        h = self.m.exact
        active = np.flatnonzero(np.any(z != 0, axis=0))
        return z[:, active] @ (h[active][:, a] - h[active][:, c])

    def power(self, z):
        f = self.fields(z)
        return (f * f).sum(axis=1)

    def test_bill_from_contacts(self):
        for n, p in self.samples:
            for j, t in b.EXITS.items():
                expected = self.power(n) - self.power(p + b.charge((), (j,)))
                gaps = []
                for pair in b.CARDS:
                    R = b.bank(*pair)
                    N = n + R + b.charge((), (12,))
                    P = p + R + b.charge((), (16, t))
                    gaps.append(self.power(N) - self.power(P))
                self.assertTrue(np.array_equal(sum(gaps), 2 * expected))
                self.assertTrue(np.any(gaps[0] != expected))

    def test_interaction_from_neutral_records(self):
        pilot = self.samples[0][1][0]
        anchor = self.fields((pilot + b.charge((), (17,)))[None, :])
        switch = self.fields((b.charge((), (65,)) - b.charge((), (17,)))[None, :])
        offset = (
            self.power((pilot + b.charge((), (65,)))[None, :])[0]
            - (anchor * anchor).sum()
        )
        for _, p in self.samples:
            f = self.fields(p + b.charge((), (17,)))
            g = self.fields(p + b.charge((), (65,)))
            actual = (g * g - f * f).sum(axis=1)
            self.assertTrue(
                np.array_equal(actual - offset, 2 * ((f - anchor) * switch).sum(axis=1))
            )

    def test_false_bank(self):
        # Invert which switch site holds colour on only one of the two cards.
        n, p = self.samples[1]
        q = p + b.charge((), (17,))
        r = b.bank(*b.CARDS[0]) + b.charge((), (0,))
        delta = self.power(n + r) - self.power(q + r) - self.power(n) + self.power(q)
        self.assertGreater(np.max(abs(delta)), 18 * self.m.den**2 // 4)

    def test_return_sign_changes(self):
        n, p = [
            b.clock.records(k)[:, :10] @ np.eye(80, dtype=int)[list(b.REVERSAL)]
            for k in (0, 1)
        ]
        w = b.clock.weight(2)
        for j, sign in ((0, 1), (17, -1), (65, -1)):
            delta = self.power(n) - self.power(p + b.charge((), (j,)))
            self.assertGreater(
                sign * sum(w[k] * d for k, d in zip(b.clock.KEYS, delta)), 0
            )
