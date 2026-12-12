"""Independent radius, current and moving covariance checks."""

from itertools import product
import json
import unittest

from . import read


class MovingTip(unittest.TestCase):
    def test_record(self):
        receipt = json.loads(read.RECEIPT.read_bytes())
        self.assertEqual(read.check(receipt["input"]), receipt["output"])

    def test_non_source_control(self):
        data = json.loads(read.RECEIPT.read_bytes())["input"]
        data["original_rank_and_both_changes_thirds"][4][2] = 3
        with self.assertRaises(AssertionError):
            read.check(data)

    def test_profile(self):
        data = json.loads(read.RECEIPT.read_bytes())["input"]
        r = [0, 1, 2, 3, 4, 3, 2]
        for c in [0, 1]:
            histories = [read.evolve(w, c) for w in product((0, 1), repeat=6)]
            for j in range(1, 7):
                x = [e[j - 1]["difference"] for e in histories]
                d = data["distances"][j]
                self.assertEqual(
                    sum(sum(v * i * i for v, i in zip(a, d)) for a in x),
                    (2 * c - 1) * 32 * r[j] ** 2,
                )
                # Covariance of tip with every shell around it in units e^2.
                for k in range(max(d) + 1):
                    cov128 = sum(
                        (2 * a[j] - 1) * sum(v for v, i in zip(a, d) if i == k)
                        for a in x
                    )
                    self.assertEqual(cov128, 32 if k == 0 else -32 if k == 1 else 0)

    def test_reference_changes(self):
        for w in product((0, 1), repeat=6):
            neutral, positive = [read.evolve(w, c) for c in (0, 1)]
            for a, b in zip(neutral, positive, strict=True):
                self.assertEqual(a["trial"][1:], b["trial"][1:])
                self.assertEqual(a["current_thirds"], b["current_thirds"])
                self.assertEqual(b["trial"][0] - a["trial"][0], 3)
