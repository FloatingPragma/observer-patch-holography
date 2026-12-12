"""Instrument controls and exact finite bounds, runnable without the mounted release."""

import json
import sys
from pathlib import Path
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling modules are imported by bare name
from census import validate  # noqa: E402
from repeats import allowed, LABELS  # noqa: E402

HERE = Path(__file__).resolve().parent


class Controls(unittest.TestCase):
    def test_cancellation_and_corruption(self):
        # At this strict pair the outward charge transfer removes an opening change.
        row = [3, -3, 0, 0, 3, -3, 0, -3, 2, 2]
        validate(*row)
        self.assertNotEqual(row[2] - row[0], 0)
        self.assertEqual(row[4] - row[0], 0)
        for i in (1, 2, 4, 9):
            altered = row.copy()
            altered[i] += 1
            with self.assertRaises(ValueError):
                validate(*altered)

    def test_complete_support(self):
        m = json.loads((HERE / "repeats.json").read_bytes())
        support = set()
        for i, name in enumerate(LABELS):
            entry = m["booked"][name]
            self.assertEqual(
                set(map(tuple, entry["allowed_settled_charges"])), allowed(i)
            )
            self.assertEqual(len(entry["counts_each_shot"]), 3)
            for counts in entry["counts_each_shot"]:
                self.assertTrue(min(counts) > 0)
                self.assertEqual(sum(counts), entry["pairs"])
            support.update(b - a for a, b in allowed(i))
        self.assertEqual(support, {-4, -3, -1, 0, 1, 3, 4})
        self.assertNotIn((0, 0), allowed(6))

    def test_totals(self):
        a = json.loads((HERE / "observer-census.json").read_bytes())
        b = json.loads((HERE / "repeats.json").read_bytes())
        table = np.asarray(list(a["signed_change_from_minus4_to_plus4"].values()))
        total = a["booked"]["total"]
        self.assertEqual(table.sum(), total)
        self.assertEqual(total - table[:, 4].sum(), a["booked"]["moving"])
        self.assertEqual(sum(b["distinct_transfers_1_to_3"]), total)
        self.assertEqual(sum(b["nonzero_on_0_to_3_shots"]), total)
        self.assertEqual(sum(a["terminal_status"]), a["reporting"])
        self.assertEqual(sum(a["acquired_trial_counts"]), a["terminal_status"][1])
        self.assertEqual(
            a["booked"]["neither_moving"], a["booked"]["no_station_moving"]
        )
        self.assertEqual(a["booked"]["neither_formed"], a["booked"]["no_station"])


if __name__ == "__main__":
    unittest.main()
