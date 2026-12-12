"""Independent checks on the deposited finite counts. No native arrays needed."""

import json
from math import fsum, log2
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent


def entropy(counts):
    n = sum(counts)
    return -fsum((v / n) * log2(v / n) for v in counts if v)


def columns(table):
    return list(zip(*table, strict=True))


def total_rows(table):
    return list(map(sum, table))


class Information(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        receipt = json.loads((HERE / "readings.json").read_text())
        cls.receipt = receipt
        cls.rows = {r["id"]: r for r in receipt["rows"]}
        cls.pairs = {r["id"]: r for r in receipt["comparisons"]}
        if len(cls.rows) != len(receipt["rows"]) or len(cls.pairs) != len(
            receipt["comparisons"]
        ):
            raise AssertionError("Duplicate IDs")

    def test_symbols(self):
        for r in self.rows.values():
            c = r["counts"]
            self.assertEqual(r["n"], sum(c))
            self.assertEqual(r["support"], sum(x > 0 for x in c))
            self.assertEqual(len(c), len(r["labels"]))
            self.assertAlmostEqual(r["bits"], entropy(c), places=11)
            self.assertAlmostEqual(r["max_bits"], log2(len(c)), places=11)
            self.assertLessEqual(r["bits"], r["max_bits"])
        self.assertEqual(
            self.rows["observer0"]["counts"], [13014337, 65111335, 13023438]
        )
        self.assertEqual(
            self.rows["reporting"]["counts"], [13381231, 66949321, 13391129]
        )

    def test_posterior(self):
        for r in self.pairs.values():
            table = r["counts"]
            x = total_rows(table)
            y = total_rows(columns(table))
            n = sum(x)
            self.assertEqual(r["n"], n)
            self.assertEqual(len(x), len(r["x_labels"]))
            self.assertEqual(len(y), len(r["y_labels"]))
            self.assertAlmostEqual(r["x_bits"], entropy(x), places=11)
            self.assertAlmostEqual(r["y_bits"], entropy(y), places=11)
            self.assertAlmostEqual(r["joint_bits"], entropy(sum(table, [])), places=11)
            self.assertAlmostEqual(
                r["x_given_y_bits"],
                sum(v * entropy(c) for v, c in zip(y, columns(table))) / n,
                places=11,
            )
            self.assertAlmostEqual(
                r["y_given_x_bits"],
                sum(v * entropy(c) for v, c in zip(x, table)) / n,
                places=11,
            )
            info = 0
            for col, e in zip(columns(table), r["given_y"], strict=True):
                if not sum(col):
                    self.assertIsNone(e)
                    continue
                self.assertEqual(e["n"], sum(col))
                self.assertAlmostEqual(e["remaining_bits"], entropy(col), places=11)
                gain = fsum(
                    k * log2((k * n) / (v * sum(col))) for k, v in zip(col, x) if k
                )
                self.assertAlmostEqual(e["shift_bits"], gain / sum(col), places=11)
                info += gain
            self.assertAlmostEqual(info / n, r["mutual_bits"], places=11)

    def test_guard(self):
        table = self.pairs["pair_primary"]["counts"]
        # Only the two oriented opposite extremes can trigger a transfer.
        self.assertTrue(
            all(
                (not left or i == 2) and (not r or i == 6)
                for i, (left, _, r) in enumerate(table)
            )
        )
        self.assertEqual(
            self.pairs["guard_U"]["counts"], [[119530277, 0], [2006862, 2002588]]
        )
        self.assertEqual(
            self.pairs["pair_U"]["counts"], [[b, a + c] for a, b, c in table]
        )
        # The zero-reference contrast erases exactly the signed distinction in the informative cases.
        gap = (
            self.pairs["pair_primary"]["mutual_bits"]
            - self.pairs["pair_U"]["mutual_bits"]
        )
        self.assertAlmostEqual(
            gap, self.pairs["primary_U"]["x_given_y_bits"], places=11
        )
        self.assertEqual(
            self.pairs["guard_U"]["mutual_bits"],
            self.pairs["guard_primary"]["mutual_bits"],
        )

    def test_bookings(self):
        for i in range(3):
            booked = self.rows["booked" if i == 0 else f"booked_{i}"]
            pair = self.pairs[f"charge_pair_{i}"]
            route = self.pairs[f"route_{i}"]
            for row, label in zip(pair["counts"], pair["x_labels"]):
                a, b = map(int, label.split(","))
                self.assertEqual(sum(row), row[booked["labels"].index(str(b - a))])
            for item in [pair, route]:
                self.assertEqual(total_rows(columns(item["counts"])), booked["counts"])
        self.assertEqual(self.pairs["returned"]["y_bits"], 0)
        self.assertGreater(self.pairs["outward"]["x_given_y_bits"], 0)
        self.assertEqual(self.pairs["peer_copy"]["y_given_x_bits"], 0)
        self.assertEqual(self.receipt["controls"]["unpaired_peer"]["mutual_bits"], 0)


if __name__ == "__main__":
    unittest.main()
