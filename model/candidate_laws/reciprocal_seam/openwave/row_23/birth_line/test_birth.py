"""Controls on chirality, independent frequency, parked exchange and route."""

import json
import unittest

import numpy as np

from .measure import birth, unitaries
from .read import HERE, decode


class TestBirth(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((HERE / "records.json").read_bytes())

    def test_predictions(self):
        self.assertEqual(
            decode(self.data), json.loads((HERE / "comparison.json").read_bytes())
        )

    def test_price_direction(self):
        self.data["cases"][0]["costs"][0][-1] = "-25/306"
        with self.assertRaises(AssertionError):
            decode(self.data)

    def test_swapped_timing(self):
        a, b = self.data["banks"][:2]
        a["switch"], b["switch"] = b["switch"], a["switch"]
        with self.assertRaises(AssertionError):
            decode(self.data)

    def test_unresponsive_receiver(self):
        bank = self.data["banks"][2]
        for row in bank["mobile_and_total"]:
            row[3] = bank["blank"]
            row[4] = [
                x + round(self.data["work_divisions"] / (9 * row[2])) for x in row[3]
            ]
        with self.assertRaises(AssertionError):
            decode(self.data)

    def test_both_phase_signs_and_no_exchange(self):
        # At balance a single short write followed by a quarter period
        # distinguishes the original sign, reversed sign and no hopping.
        v = birth(self.data["cases"][1]["strict"])
        z = np.diag([1.0, -1.0])
        for exchange in (True, False):
            h = float(exchange) * np.array([[1, -1], [-1, 1]]) / 2
            pulse = unitaries(h - z / 6, 0.01)
            U = unitaries(h, np.pi / 2) @ pulse
            signal = [(abs(U @ s) ** 2).sum(axis=1) @ [1.0, -1.0] for s in (v, z @ v)]
            if exchange:
                self.assertLess(signal[0], -0.003)
                self.assertGreater(signal[1], 0.003)
            else:
                np.testing.assert_allclose(signal, 0, atol=1e-14, rtol=0)

    def test_stationary_charge_relative_to_step(self):
        # Marking the strict word is dephasing in the measurement basis.
        # It removes, rather than boosts, its release response.
        for bank in self.data["banks"]:
            same = bank["lower_on_left"] == [self.data["work_divisions"] // 2] * 3
            self.assertEqual(same, bank["case"] == "matched")
