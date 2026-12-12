"""Calibrated released response and controls without requiring the external drive."""

import json
import unittest
import numpy as np
from . import acquire, compare, prediction
from .controls import branch_checks


class Release(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads((prediction.HERE / "comparison.json").read_bytes())

    def test_exact_addresses(self):
        self.assertEqual(branch_checks(), self.saved["native"])
        self.assertEqual(branch_checks()["quiet_cases"], 224)

    def test_calibration_only_forecast(self):
        self.assertEqual(compare.report(), self.saved)
        self.assertLess(self.saved["max_held_error"], 2e-6)
        for line, bank in zip(
            self.saved["contacts"], self.saved["detectors"], strict=True
        ):
            self.assertGreater(line["slope_lower"], 2)
            a, b = line["half_interval"]
            for test in ("half", "half_512"):
                self.assertLess(a, bank[test][0])
                self.assertLess(bank[test][0], b)
            self.assertGreater(bank["half_faster_reference"][0], b)
            self.assertEqual(bank["relative"][3][0] > 0.5, bank["home"] == 1)

    def test_terminal_copy(self):
        # A perfectly distinguishing address mark annuls the off-diagonal term.
        z, _ = compare.read()
        for site in z:
            self.assertGreater(np.max(abs(site[:, 0].imag)), 0.9)
            np.testing.assert_allclose(
                acquire.receiver(0 * site[:, 0]),
                np.tile([0.5, 0.5, 0.5, 0.25, 0.25], (len(site), 1)),
                rtol=0,
                atol=1e-14,
            )

    def test_independent_late_data(self):
        # These 270 isolated delays were known when the comparison was designed.
        old = json.loads(
            (prediction.PAIR.parent / "delayed_contact/controls.json").read_bytes()
        )
        raw = np.asarray(old["isolated"]) / old["divisions"]
        obs, _ = compare.read()
        self.assertEqual(raw.shape, (3, 270, 2))
        np.testing.assert_allclose(
            (2 * raw[..., 0] - 1) - 1j * (2 * raw[..., 1] - 1),
            obs[:, :270, 0],
            atol=3e-12,
            rtol=0,
        )

    def test_other_birth_reverses_sign(self):
        for transfer in self.saved["transfers"]:
            v = transfer["gain"]
            self.assertLess(v[0] * v[3], 0)
            self.assertLess(v[1] * v[2], 0)
            self.assertLess(
                abs(
                    transfer["predicted_zero_unread"] - transfer["measured_zero_unread"]
                ),
                1e-7,
            )
            self.assertFalse(transfer["line_signs_agree"])
            self.assertLess(
                max(abs(g - 1 / 18) for g in transfer["electrical_interval"]), 1e-9
            )
            self.assertGreater(min(transfer["planted_interval"]), 0.058)
            self.assertGreater(transfer["changed_conversion_max_residual"], 0.2)

    def test_pulse_control(self):
        obs, fields = compare.read()
        fields[:, 1, 0] *= 1.05
        with self.assertRaises(AssertionError):
            compare.different_pair(1, 0, obs[1], prediction.contrasts(1), fields)

    def test_geometric_impulse(self):
        for w in (0.06, 0.37, 1.3):
            for s in (0.04, 0.067, 0.12):
                raw = compare.area(np.sin(w * prediction.TIMES), s)
                self.assertAlmostEqual(raw, float(compare.pole(s, w)), places=10)
