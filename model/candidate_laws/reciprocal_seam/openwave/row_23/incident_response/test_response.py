"""Cross-check mode truncation, undeformed coherent controls and sensitivity."""

import json
from math import cos, sqrt
import unittest

import numpy as np
from . import acquire as a, read


class Response(unittest.TestCase):
    def setUp(self):
        self.p = json.loads((a.HERE / "prices.json").read_bytes())
        self.v = json.loads((a.HERE / "moments.json").read_bytes())
        self.cal = json.loads(a.PULSE.read_bytes())

    def test_result(self):
        self.assertEqual(
            read.report(), json.loads((a.HERE / "comparison.json").read_bytes())
        )

    def test_larger_dimension(self):
        alt = a.run(False, 32)
        for b, c in zip(alt["banks"], self.p["banks"], strict=True):
            np.testing.assert_allclose(b["cases"], c["cases"], rtol=0, atol=10)

    def test_independent_displacements(self):
        # Coherent characteristic functions instead of a Fock-space matrix.
        f, p, _ = a.native.preparation(a.native.LDC.resolve(), None)
        alpha = a.native.Instrument(f, p).alpha[:, 0]
        for bank in self.p["banks"]:
            ramp = 1 - np.exp(1j * f.phi * bank["N"])
            for idx, beta in enumerate((ramp * alpha, ramp * ramp * alpha)):
                one = 1 - abs(beta) ** 2
                random = (np.cos(2 * beta.real) + np.cos(2 * beta.imag)) / 2
                for j, case in enumerate(bank["cases"]):
                    v, s, m = [read.contrasts(x, self.p["unit"])[idx] for x in case]
                    self.assertLess(abs(s / v - one[j]), 1e-11)
                    self.assertLess(abs(m / v - random[j]), 1e-11)

    def test_nonclassical_margin(self):
        x = read.report()["banks"][1]["example"]
        g = 3 * (
            self.cal["banks"]["registered"]["scale"]
            + self.cal["banks"]["registered"]["error"]
        )
        conservative = cos(g * sqrt(x["difference_power"] + 1e-6))
        self.assertGreater(conservative - x["one_ratio"], 0.000538)
        self.assertGreater(x["matched_random_ratio"], x["classical_lower"])

    def test_failures(self):
        for bank in self.p["banks"]:
            ground, q, _ = bank["cases"][25]
            # Add five percent to the induced loss without changing the mark.
            for i in (4, 5):
                q[i] += round((q[i] - ground[i]) / 20)
        with self.assertRaisesRegex(ValueError, "phase and power"):
            read.compare(self.p, self.v, self.cal)
        self.setUp()
        self.p["modes"][5][2] += 10**7
        with self.assertRaisesRegex(ValueError, "spatial scale"):
            read.compare(self.p, self.v, self.cal)
        self.setUp()
        self.v["powers"][3][2][2] += 10**7
        with self.assertRaisesRegex(ValueError, "matched random power"):
            read.compare(self.p, self.v, self.cal)
