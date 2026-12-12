"""Check the cycle inference from rounded pointers, without the forward reader."""

import json
from math import atan2, asin, sqrt
import unittest
from model.candidate_laws.reciprocal_seam.openwave.row_14.reference_cycle.cycle import collect, RECEIPT, route


def decode(d):
    z = [complex(x - y, r - s) / (x + y) for x, y, r, s in d["pointers"]]
    assert abs(z[1] ** 2 - z[2]) < 1e-8
    t = 2 * asin(sqrt(d["clock"] / 10**15))
    return atan2(z[1].imag, z[1].real) / t


class ReferenceCycle(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = collect()

    def test_receipt(self):
        self.assertEqual(json.loads(RECEIPT.read_text()), self.r)
        self.assertEqual(
            self.r["settings"][0]["target"], self.r["settings"][2]["target"]
        )

    def test_prior_and_vacancy_prediction(self):
        old = json.loads(
            (RECEIPT.parents[1] / "return_threshold/blocks.json").read_bytes()
        )
        previous = old["stopped"]["transfer"]["ideal"]["release"]
        for row in self.r["settings"]:
            if row["a"] == 1:
                v = row["parking"]["2"]
                companion = decode(v["P"]) - decode(v["N"]) + v["P"]["added"]
                self.assertAlmostEqual(
                    previous - companion, decode(row["readings"]["both"]), 8
                )
                self.assertAlmostEqual(
                    previous - 2 * companion, decode(row["readings"]["outer_twice"]), 8
                )
        self.assertEqual(old["manifest_sha256"], self.r["manifest_sha256"])

    def test_evacuated(self):
        for p in (0, 1):
            for r in (2, 3):
                self.assertEqual(
                    route(p, r),
                    [
                        9 * p * k
                        for k in list(range(1, r + 1)) + list(range(r - 1, -1, -1))
                    ],
                )
        for row in self.r["settings"]:
            a = row["a"]
            theoretical = 0.5 + a / 4 - sqrt(0.25 + (a / 4) ** 2)
            for r, v in row["parking"].items():
                u = decode(v["N"])
                d = decode(v["P"]) - u
                self.assertAlmostEqual(u, 8, 9)
                self.assertLess(d, 0)
                self.assertAlmostEqual(d + a * int(r) / 2, theoretical, 9)

    def test_held_sign_and_profile(self):
        for row in self.r["settings"]:
            orig, both, outer, inner, rev = map(decode, row["readings"].values())
            cost = row["parking"]["2"]["corrected"]
            self.assertTrue(orig > 0 > both)
            self.assertAlmostEqual(orig - cost, both, 8)
            self.assertAlmostEqual(orig - 2 * cost, outer, 8)
            self.assertAlmostEqual(both, -rev, 8)
            self.assertAlmostEqual(inner - both, both + cost + 5 * row["a"] / 18, 8)
            self.assertGreater(inner - both, 0.15)
            self.assertTrue(
                all((q > 0) == (i < 2) for i, q in enumerate(row["neutral_shells"]))
            )
            self.assertAlmostEqual(sum(row["neutral_shells"]), 0, 8)

    def test_local_and_global(self):
        x = self.r["settings"][0]
        y = self.r["offset_control"]
        self.assertTrue(x["target"] > 0 > y["target"])
        self.assertAlmostEqual(
            decode(x["readings"]["both"]), decode(y["readings"]["both"]), 8
        )
        self.assertAlmostEqual(
            x["parking"]["2"]["corrected"] - y["parking"]["2"]["corrected"], 0.5, 8
        )
        # An always-on price for all stocks cancels on both arms,
        # including where the parked vacancy receives the charged label.
        for row in self.r["settings"]:
            r = row["return_P"]
            for lam in (-2, 0, 2):
                a = row["target"] + lam
                c = row["parking"]["2"]["corrected"] + lam
                self.assertAlmostEqual(a - c - r, decode(row["readings"]["both"]), 8)
                # Repeating a local pulse changes its measured action,
                # but it does not change the single retained contribution.
                rxs = row["readings"]
                self.assertAlmostEqual(
                    a + row["target"] - c - r, decode(rxs["inner_twice"]), 8
                )
                self.assertAlmostEqual(
                    a - c - row["parking"]["2"]["corrected"] - r,
                    decode(rxs["outer_twice"]),
                    8,
                )
                if lam == -2:
                    self.assertLess(a, 0)
                for v in row["parking"].values():
                    self.assertAlmostEqual(c - (v["P"]["added"] + lam), v["omitted"], 8)
