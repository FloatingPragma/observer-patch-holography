"""Reconstruct held circulations and error margins without a propagation engine."""

from fractions import Fraction as Q
import json
from pathlib import Path
import unittest

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.quantum_words import (
    measure,
    survey,
    support,
    ruler,
)

HERE = Path(__file__).resolve().parent
BOOK = json.loads((HERE / "readings.json").read_text())


class Checks(unittest.TestCase):
    def test_sharp_history_confusability(self):
        witness = support.support()
        self.assertEqual(witness, json.loads((HERE / "support.json").read_text()))
        self.assertLess(witness["with_counts"], 0.281)
        self.assertEqual(len(witness["counted_classes"]["30"]), 4)

    def test_ruler_control(self):
        data = ruler.compare()
        book = json.loads((HERE / "ruler.json").read_text())
        self.assertEqual(data, book)
        self.assertLess(data["replacement"]["maximum_ruler_Mpc"], 147.05)
        self.assertGreater(data["DR2"]["maximum_ruler_Mpc"], 147.05)

    def test_all_lag_circulations(self):
        # Recur on the two signed boundary sums after lifting them to their
        # neighbouring joins. Never use a hidden eigenvalue or a face momentum.
        cols, corners, depth = survey.restore()
        gram = [
            [sum(Q(u * col.get(e, 0)) for e, u in k.items()) for col in cols]
            for k in cols
        ]
        transfer = [
            [Q(2, 3 * corners[j]) * value for j, value in enumerate(line)]
            for line in gram
        ]
        data = BOOK["records"]
        histories = []
        for source in (0, 2):
            old = [3 * row[source] for row in gram]
            cur = old.copy()
            history = []
            for _ in range(2 * max(depth) + 1):
                history.append((cur[0], cur[2]))
                nxt = [
                    2 * a - b - sum(v * cur[j] for j, v in enumerate(row) if v)
                    for a, b, row in zip(cur, old, transfer, strict=True)
                ]
                old, cur = cur, nxt
            histories.append(history)
        for i, arms in enumerate(data["signed_circulations_in_billionths"]):
            for (a, b), measured in zip(data["order"], arms, strict=True):
                for j in range(2):
                    pred = a * histories[0][i][j] + b * histories[1][i][j]
                    self.assertLessEqual(abs(pred * 10**9 - measured[j]), Q(1, 2))

    def test_missing_contact_control(self):
        # Keep the intact hexagons only. The opposed mode no longer reaches other faces.
        cols, corners, _ = survey.restore()
        x = [
            sum((cols[0].get(k, 0) - cols[2].get(k, 0)) * v for k, v in c.items())
            for c in cols
        ]
        self.assertEqual(x[:3], [6, 0, -6])
        self.assertEqual(36 - sum(xj * xj for xj in x[:3]) // 3, 12)
        measured = 36 - sum(Q(2 * y * y, k) for y, k in zip(x, corners, strict=True))
        self.assertEqual(measured, Q(911, 90))
        self.assertGreater(measured, 10)
        self.assertGreater(len(BOOK["records"]["extra_first_responses"]), 0)
        with self.assertRaises(AssertionError):
            measure.certify(Q(78) + Q(1, 100))

    @pytest.mark.collider
    def test_different_passive_boundaries(self):
        cols, corners, _ = survey.restore()
        e = sorted(set.union(*map(set, cols)))
        c = np.array([[col.get(s, 0) for col in cols] for s in e])
        d = np.column_stack((c, -c.sum(1)))
        m = measure.load(measure.LDC / "science/pair_field/model.py")
        figures = []
        for extra in (0, 1000):
            a = np.r_[np.array(corners) / 6, abs(d[:, -1]).sum() / 6 + extra]
            chart = measure.SimpleNamespace(
                area=a,
                C=measure.csr_matrix(d),
                G=measure.csr_matrix((len(e), 0)),
                F=len(a),
            )
            field = m.Field(chart)
            ans = measure.projectors(field, 3 * (c[:, 0] - c[:, 2]))
            self.assertLess(max(ans["individual_errors"]), 0.009)
            figures.append(ans["mean_quanta"])
        self.assertNotEqual(*figures)

    def test_idle_false_claim(self):
        # Kappa controls the coherent overlap. At twice the action the same
        # first return fails to give even antipodal distinguishability of .98.
        mu = BOOK["control"]["mean_quanta"]
        self.assertLess(np.sqrt(1 - np.exp(-4 * mu / 2)), 0.98)
        # With the declared kappa the time tag flips the conclusion.
        self.assertGreater(np.sqrt(1 - np.exp(-4 * mu)), 0.98)
        self.assertLess(np.sqrt(1 - np.exp(-3)), 0.98)


if __name__ == "__main__":
    unittest.main()
