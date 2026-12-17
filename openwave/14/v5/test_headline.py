"""Independent charge-bin and registration controls for the Python 3.10+ replay."""

import json
import runpy
import unittest
from hashlib import sha256
from math import hypot, pi, sin
from pathlib import Path

ROOT = Path(__file__).resolve().parent
API = runpy.run_path(str(ROOT / "headline.py"))


def load(name):
    return json.loads((ROOT / "data" / (name + ".json")).read_bytes())


class ChargeProfile(unittest.TestCase):
    def test_stored_and_control(self):
        rec = json.loads((ROOT / "RECEIPT.json").read_bytes())
        result = API["replay"]()
        self.assertEqual(result, rec["headline"])
        out = json.dumps(result, sort_keys=True, indent=2) + "\n"
        self.assertEqual(sha256(out.encode()).hexdigest(), rec["stdout_sha256"])
        n, p = [result["arms"][k]["shells"] for k in "NP"]
        self.assertAlmostEqual(sum(n), 0, places=7)
        self.assertAlmostEqual(sum(p), 1, places=7)
        self.assertGreater(n[0], 0.0085)
        self.assertLess(n[0] + n[1], -0.231)
        self.assertGreater(n[-1], 0.38)
        self.assertLess(n[2], p[2] - 2 / 9 - 0.044)
        self.assertLess(result["angle_minus"], 0)
        self.assertGreater(result["angle_minus"] + 1 / 3, 0)

    def test_forecast_from_rounded_pre_bins(self):
        # Count each straddling unordered pair once and predict the change.
        saved = load("profile")
        for k in "NP":
            h = {(f, a, b): p / 10**9 for f, a, b, p, *_ in saved[k]["bins"]}
            y = sum(a * v / 3 for (f, a, b), v in h.items())
            self.assertLess(abs(1 - sum(h.values())), 14e-9)
            before = y
            for (f, a, b), v in h.items():
                if f + a < 0 <= f + b:
                    w = hypot(pi / 4, (a - b) * (2 * f + a + b) / 216)
                    hop = (pi * sin(w) / (4 * w)) ** 2
                    y += (b - a) * (v - h[f, b, a]) * hop / 3
            _, left, right = saved[k]["centre_t0_to_4"][3]
            self.assertLess(abs(before - left / 10**9), 15e-9)
            self.assertLess(abs(y - right / 10**9), 15e-9)
            self.assertGreater(before - y, 0.003)
            self.assertEqual(y < 0, k == "N")
        self.assertLess((26 + 4 / 3) * 0.00005, 0.003)

    def test_pilot_and_count_controls(self):
        homes = API["HOMES"]
        guide, ruler, ref = map(load, ("guide", "ruler", "nine_meter"))
        guide["records"][1]["neighbors"].reverse()
        with self.assertRaises((KeyError, ValueError)):
            API["register"](guide, ruler, ref)
        short = ruler["shortcut"]
        short["trials"][0]["results"][0]["visits"] = 5
        with self.assertRaisesRegex(ValueError, "reply time"):
            API["pilot"]([homes[1], homes[6]], [[0]], short)
        # Two different origins that opening counts and projection cannot distinguish.
        self.assertEqual(ruler["counts"][0], ruler["counts"][8])
        self.assertEqual(ruler["receipt_positions"][0], ruler["receipt_positions"][8])
        self.assertEqual(ruler["nine"]["trials"][0]["results"][-1]["visits"], 8)

    def test_held_radii(self):
        ruler, profile = load("ruler"), load("profile")
        self.assertEqual(API["radii"](ruler, profile), [4, 3, 2, 1, 0, 1, 2, 3, 4])
        ruler["counts"][4][6] += 1
        with self.assertRaisesRegex(ValueError, "range disagreement"):
            API["radii"](ruler, profile)
        ruler = load("ruler")
        q = profile["N"]["profile"]
        q[3], q[4] = q[4], q[3]
        self.assertLess(q[4], 0)
        with self.assertRaisesRegex(ValueError, "terminal reading"):
            API["radii"](ruler, profile)

    def test_preparation_and_colour(self):
        for matrix in API["SWAPS"]:
            for u in range(5):
                x = [int(i == u) for i in range(5)]
                y = API["multiply"](matrix, x)
                self.assertEqual(API["multiply"](matrix, y), x)
                self.assertAlmostEqual(API["inner"](y, y), 1)
        # Destroy a coefficient of the calibrated line, keeping the contact chart.
        launch = load("launches")
        launch["N"][0][0] = [0, 0]
        ref = load("nine_meter")
        with self.assertRaisesRegex(ValueError, "terminal reading|normalization"):
            API["release"]("N", launch, ref["active"], load("profile")["N"], ref["N"])


if __name__ == "__main__":
    unittest.main()
