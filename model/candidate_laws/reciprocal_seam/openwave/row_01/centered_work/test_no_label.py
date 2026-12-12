"""Test inference, its scope, and indistinguishable comparisons at fewer settings."""
from fractions import Fraction as F
import json
from random import Random
import unittest
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.centered_work import no_label as m


class WorkInference(unittest.TestCase):
    @pytest.mark.collider
    def test_receipt(self):
        self.assertEqual(json.dumps(m.study(), indent=2, default=str)+'\n',
                         (m.HERE/'no_label.json').read_text())

    def test_complete_lists_match(self):
        for settings in [(2, 5), (0, 1, 2, 3), (-77, -2, 7, 214),
                         (F(-1, 3), F(1, 7), F(6, 5), F(100, 31))]:
            whole, mixture = m.signed_alias(settings)
            def predict(group, x):
                return sorted(b + a*x for a, b in group)
            for t in settings:
                self.assertEqual(predict(whole, t), predict(mixture, t))
            self.assertNotEqual(predict(whole, max(settings)+1),
                                predict(mixture, max(settings)+1))
            self.assertEqual({q for q, _ in whole}, {0, 2})
            self.assertIn(1, {q for q, _ in mixture})

    def test_affine_costs(self):
        rng = Random(20261212)
        for n in range(1, 12):
            for g in [F(3), F(-5, 7)]:
                slopes = [F(rng.randint(-15, 15), 13) for _ in range(n)]
                weights = [F(2*(k+1), n*(n+1)) for k in range(n)]
                intercepts = [F(rng.randint(-35, 35), 5) for _ in slopes]
                panel = []
                for t in range(5):
                    idle = F(t**3, 11)
                    shots = [(p, idle+b+g*x*t) for p, b, x in
                             zip(weights, intercepts, slopes, strict=True)]
                    rng.shuffle(shots)
                    panel.append((idle, idle+g*t-5, shots))
                factors = [x*(x-1) for x in slopes]
                self.assertEqual(m.infer(panel), tuple(
                    sum(p*r**k for p, r in zip(weights, factors, strict=True)) for k in [1, 2]))

    def test_zero_gain_is_unresolved(self):
        with self.assertRaisesRegex(ValueError, 'nonzero affine'):
            m.infer([(F(), F(1), [(F(1), F(1))])]*5)
