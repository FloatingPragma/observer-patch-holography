"""Can the clock alone predict the entire normalized change?"""

import json
from math import acosh, cosh, sqrt
from pathlib import Path
from unittest import TestCase


class Onset(TestCase):
    def test_clock_only(self):
        root = Path(__file__).parent
        source = json.loads((root / "records.json").read_bytes())
        study = json.loads((root / "comparison.json").read_bytes())
        unit = source["unit"]
        self.assertEqual(len(study["rows"]), 36)
        self.assertEqual(len(study["rise"]), 7)
        for raw, row in zip(source["rows"], study["rows"], strict=True):
            self.assertEqual(
                (raw["contact"], raw["inside"], raw["dwell"], raw["changed"]),
                (row["pair"], row["inside"], row["records"], row["changed"]),
            )
            # No radius, phase, prices or broad-window data enter the prediction.
            first, second = raw["jump"][:2]
            c = second / (2 * first) - 1
            self.assertLess(c, -0.50)
            self.assertAlmostEqual(first / unit, 0.75, places=11)
            self.assertLess(abs(acosh(2 - c) - row["half"]), 1e-9)
            for s, price in zip(study["rise"], row["held"], strict=True):
                self.assertLess(
                    abs((1 - c) / (cosh(s) - c) - price / row["static"]), 1e-8
                )
            # A second meaning of size can be checked from the deployed mixture.
            if (
                row["pair"][0] == 100
                and row["records"] == 12
                and (row["changed"] == "native" and row["inside"] in (0, 5))
            ):
                p = raw["base"]["charges"][2] / unit
                self.assertGreater(row["radius"] - sqrt(p * (1 - p)), 0.004)
