"""Check the four-dimensional bright limit and perturb each separate reader."""

from copy import deepcopy
from itertools import combinations
import json
import unittest
import numpy as np

from . import acquire as a
from . import read as r


class TwoCut(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads((a.HERE / "records.json").read_bytes())
        cls.comparison = r.run(cls.doc)

    def test_separate_measurements(self):
        report = json.loads((a.HERE / "comparison.json").read_bytes())
        for expected, found in zip(report["trials"], self.comparison["trials"]):
            for key in (
                "price",
                "forecast",
                "matrix",
                "joined",
                "bright",
                "static",
                "radius",
                "determinant",
            ):
                np.testing.assert_allclose(
                    found[key], expected[key], atol=5e-11, rtol=0
                )
            self.assertLess(found["joined_max"], 1e-8)
            self.assertLess(found["held_max"], 1e-8)
            self.assertLess(abs(found["elastic_half"] - found["spatial_half"][3]), 0.01)
            self.assertGreater(found["elastic_half"] - found["spatial_half"][6], 0.5)
            self.assertIsNone(found["spatial_half"][7])
            self.assertGreater(
                min(abs(found["matrix"][3][j][1 - j]) for j in range(2)), 0.01
            )

    def test_dark_and_visible(self):
        ledger, seed, gates = a.hardware()
        F = np.array([item["F"] for item in ledger])
        elect = np.diag(np.exp(-1j * np.sum(F**2, axis=1) / 9))
        d = np.array([0, 1, 0, -1 / np.sqrt(2), -1 / np.sqrt(2)]) / np.sqrt(2)
        for g in gates:
            np.testing.assert_allclose(g @ d, d, atol=1e-14)
        for j in (0, 1):
            np.testing.assert_array_equal(F[:, j] * d, np.array([1, -1])[j] * d)
        for trial, row in zip(self.doc["trials"], self.comparison["trials"]):
            i, j = trial["order"]
            U = gates[j] @ gates[i] @ elect
            z, v = np.linalg.eig(U)
            w = z[abs(d @ v) < 1e-9]
            self.assertEqual(len(w), 4)
            gaps = sorted(abs(np.angle(x / y)) for x, y in combinations(w, 2))
            np.testing.assert_allclose(gaps, row["bright"], atol=1e-10, rtol=0)
            rho, ages = a.stationary(U, seed)
            np.testing.assert_array_equal(trial["ages"], a.ticks(ages))
            np.testing.assert_array_equal(trial["initial"], a.ticks(np.diag(rho).real))
            self.assertGreater(min(ages), -1e-14)
            self.assertAlmostEqual(sum(ages), 1)

    def test_reject_altered_records(self):
        for key in ("calibration", "local", "joint", "idle", "direct"):
            doc = deepcopy(self.doc)
            t = doc["trials"][0]
            if key == "calibration":
                t["quarter"][0][10][0] += 10**9
            if key == "local":
                t["visits"][0]["means"][1][1] += 10**8
            if key == "joint":
                t["joint"][1][4] += 10**8
            if key == "idle":
                t["mark_and_idle"][1] = 1
            if key == "direct":
                doc["ledger"][2]["F"][0] += 1
            with self.subTest(key=key), self.assertRaises(AssertionError):
                r.run(doc)

    def test_profile_or_single_line_controls(self):
        for row in self.comparison["trials"]:
            measured = np.array(row["price"])
            rank_one = np.outer(measured[:, 0] / measured[0, 0], measured[0])
            self.assertGreater(abs(rank_one[6, 1] - measured[6, 1]), 2e-4)
            self.assertGreater(measured[3, 1], 0)
            self.assertLess(row["static_contributions"][0][1], 0)
            # A profile at a single time is compatible with a marked charge.
            self.assertLess(row["static"][0], -0.20)


if __name__ == "__main__":
    unittest.main()
