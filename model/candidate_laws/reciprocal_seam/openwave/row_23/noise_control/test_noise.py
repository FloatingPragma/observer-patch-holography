"""Known transfer, bad timing, missing direction and receiver controls."""

from copy import deepcopy
import json
import unittest

import numpy as np

from . import read as r
from ..pair_response import measure as native


class Calibration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((r.HERE / "records.json").read_text())
        cls.report = r.read(cls.data)

    def fit(self, b):
        d = self.data
        return r.fit(
            d["endpoints"], d["selected"], d["signs"], b["fringes"], d["denominator"]
        )

    def test_contacts_and_ground(self):
        field, pairs, meta = native.preparation(native.LDC, None)
        f = field.chart
        self.assertEqual(f.seams.tolist(), self.data["endpoints"])
        self.assertEqual([p["seam"] for p in pairs], self.data["pairs"])
        self.assertEqual(
            {k: meta[k] for k in self.data["provenance"]}, self.data["provenance"]
        )
        # Independent direct grounded solve and propagation in untransformed seam units.
        G = f.G.toarray()[:, 1:]
        P = G @ np.linalg.solve(G.T @ G, G.T)
        impuls, _ = field.classical(np.eye(f.S), 65, watch=np.arange(f.S))
        self.assertEqual(impuls.shape, (65, 105, 105))
        for name, bank in self.data["cases"].items():
            u, phi, x, _, _ = self.fit(bank)
            actual = np.eye(f.S) - u @ u.T
            np.testing.assert_allclose(actual, P, atol=1e-11, rtol=0)
            decoded, _ = r.optical(u, phi, x, np.arange(f.S))
            np.testing.assert_allclose(decoded, impuls, atol=2e-6, rtol=0)
            w = 18 * (1 - np.cos(phi))
            expected = {
                "ground": np.ones_like(w),
                "high": 1 + 2 * w / 9,
                "low": 3 - 2 * w / 9,
            }[name]
            np.testing.assert_allclose(
                x / np.tan(phi / 2) / self.report[name]["theta"],
                expected,
                atol=1e-6,
                rtol=0,
            )

    def test_gains(self):
        for bank in self.report.values():
            self.assertLess(bank["max_complex_error"], 1e-5)
            self.assertLess(bank["max_gain_error"], 0.001)
            for row in bank["arms"]:
                self.assertGreater(abs(row["observed"]), 1e-3)
                self.assertLess(abs(row["prediction"] - row["observed"]), 1e-5)
                self.assertLess(abs(row["theta"] * 12 - 1), 0.001)
                self.assertGreater(row["lag_error"], 1e-5)
                self.assertGreater(row["changed_error"], 1e-5)

    def test_mixed_spectra(self):
        d = deepcopy(self.data)
        d["cases"]["high"]["masks"] = d["cases"]["low"]["masks"]
        bank = r.read(d)["high"]
        # Noise is visible in the complex reading and invisible to this phase ratio.
        self.assertGreater(bank["max_complex_error"], 0.003)
        self.assertLess(bank["max_gain_error"], 0.001)
        d["cases"]["high"]["fringes"][1] = d["cases"]["low"]["fringes"][1]
        with self.assertRaises(ValueError):
            r.read(d)

    def test_marked_and_changed_readout(self):
        with self.assertRaises(ValueError):
            r.contrast(np.ones((2, 3)) / 2, 1)
        d = deepcopy(self.data)
        fac = d["denominator"]
        for case in d["cases"].values():
            # Insert a calibrated mask action mimicking a 5% gain increase at high rate.
            raw = case["masks"][2]
            a, b = r.contrast(raw, fac)
            changed = b * np.exp(0.05j * np.angle(b / a))
            raw[1] = (
                np.rint(
                    fac
                    / 2
                    * np.array([1 + changed.real, 1 - changed.imag, 1 + changed.imag])
                )
                .astype(int)
                .tolist()
            )
        for case in r.read(d).values():
            self.assertGreater(case["max_gain_error"], 0.0499)
            self.assertGreater(case["max_complex_error"], 1e-5)

    def test_insufficient_or_reversed_aperture(self):
        d = deepcopy(self.data)
        d["signs"][0] *= -1
        with self.assertRaises(ValueError):
            r.read(d)
        d["selected"].pop()
        with self.assertRaises(ValueError):
            r.read(d)
