"""Independent charge geometry, intervention and timing checks."""

import json
import unittest
import numpy as np
from . import read


class Bridge(unittest.TestCase):
    def setUp(self):
        self.d = json.loads((read.HERE / "records.json").read_bytes())

    def test_prices(self):
        for row in self.d["rows"]:
            q = 1 if row["inside"] == 0 else (-4 if row["inside"] == 1 else 4)
            m = 3 if row["contact"][0] == 100 else -3
            for key in ("base", "late"):
                p = np.array(row[key]["closing"])[:, 2] / self.d["unit"]
                prices = np.array(row[key]["prices"]) / self.d["unit"]
                expected = (2 * q * (row["F"] + p * m) + q * q) / 18
                np.testing.assert_allclose(prices[:, -1], expected, rtol=0, atol=1e-11)
                np.testing.assert_allclose(
                    prices[:, 0] - prices[0, 0],
                    q * np.array([0, 1, -3]) / 9,
                    atol=1e-11,
                    rtol=0,
                )

    def test_isolated_line(self):
        for r in read.run(self.d)["rows"]:
            self.assertLess(r["delay"], 1e-9)
            self.assertLess(r["fraction"], 1e-7)
            self.assertLess(r["error"], 1e-8)
            self.assertGreater(abs(r["static"]), 1e-5)

    def test_half_crossing(self):
        results = read.run(self.d)["rows"]

        def fraction(i):
            return results[i]["held"][4] / results[i]["static"]

        self.assertLess(fraction(3), 0.49)
        self.assertGreater(fraction(5), 0.50)
        self.assertGreater(fraction(0), 0.50)
        for k in range(18):
            self.assertAlmostEqual(
                results[k]["static"], -results[k + 18]["static"], places=10
            )
            self.assertAlmostEqual(
                results[k]["half"], results[k + 18]["half"], places=10
            )

    def test_false_work(self):
        self.d["rows"][0]["base"]["prices"][1][1] += 10**7
        with self.assertRaises(AssertionError):
            read.run(self.d)

    def test_wrong_radius(self):
        self.d["rows"][3]["mean_jump"] = self.d["rows"][0]["mean_jump"]
        with self.assertRaises(AssertionError):
            read.run(self.d)

    def test_parked(self):
        r = self.d["rows"][0]
        r["base"]["prices"] = r["idle"]
        with self.assertRaises(AssertionError):
            read.run(self.d)


if __name__ == "__main__":
    unittest.main()
