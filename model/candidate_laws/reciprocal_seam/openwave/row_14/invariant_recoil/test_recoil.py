"""Independent full-spectrum propagation and single-contact detector controls."""

from fractions import Fraction
import json
import unittest

import mpmath as mp
import numpy as np

from . import recoil as r
from ..rank_motion.travel import profile


def spectrum(h):
    """No reflection blocks, low-mode truncation or double-precision gaps."""
    with mp.workdps(40):
        energies, vectors = mp.eigsy(mp.matrix(h.tolist()) / r.app.D)
        return (
            np.array([float(e - energies[0]) for e in energies]),
            np.array(vectors.tolist(), float),
        )


class Recoil(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((r.HERE / "receipt.json").read_text())
        cls.data = json.loads(json.dumps(r.refresh()))

    def enclosed(self, x, bounds, digits):
        self.assertLessEqual(bounds[0], x * 10**digits)
        self.assertLessEqual(x * 10**digits, bounds[1])

    def test_replay(self):
        self.assertEqual(self.data, self.receipt)

    def test_all_thirty_lines(self):
        for duty in self.data["readings"]:
            for p, tag in enumerate("NP"):
                h, _ = r.balance.average(p, duty["electric_duty_twice"])
                w, z = spectrum(h)
                u = z[:, 0]
                arm = duty[tag]
                self.enclosed(w[1], arm["first_frequency_x1e18"], 18)
                X = np.array(r.X, float)
                ranks = np.array(r.RANKS, float)
                weight = abs(z.T @ (X * u)) ** 2
                self.assertGreater(weight[1] / weight.sum(), 0.9997)
                full = 2 * w @ weight
                self.enclosed(full, arm["full_curvature_x1e12"], 12)
                self.enclosed(
                    2 * w[1] * weight[1] / full, arm["first_work_fraction_x1e10"], 10
                )
                for time, box in zip(r.WAITS[1:], arm["weighted_x1e18"], strict=True):
                    self.enclosed(2 * w @ (weight / (1 + (w * time) ** 2)), box, 18)
                for pulse in arm["pulses"]:
                    gamma = 2 * pulse["multiple"] * np.arctan(1 / 20)
                    launched = np.exp(9j * gamma * X) * u
                    energy = abs(z.T @ launched) ** 2 @ w
                    self.enclosed(energy, pulse["all_energy_gain_x1e12"], 12)
                    preparation = launched.reshape(10, 3)
                    total = 0.0
                    for j, band in enumerate(pulse["vacancy_left_minus_right_x1e10"]):
                        left, right = preparation[j : j + 2]
                        left_out, right_out = (
                            (left + 1j * right) / np.sqrt(2),
                            (right + 1j * left) / np.sqrt(2),
                        )
                        signal = (
                            np.linalg.norm(left_out) ** 2
                            - np.linalg.norm(right_out) ** 2
                        )
                        self.enclosed(signal, band, 10)
                        total += signal
                    self.assertAlmostEqual(
                        total * (-np.tan(gamma / 2) / 2) + energy, 0.0, 12
                    )
                    for t, band in zip(
                        self.data["rank_appointments"],
                        pulse["each_rank_envelope_x1e6"],
                        strict=True,
                    ):
                        prop = (z * np.exp(-1j * t * w)) @ z.T
                        delta = (
                            abs(prop @ launched) ** 2 - abs(prop @ launched.conj()) ** 2
                        ) / 2
                        for state in (prop @ launched, prop @ launched.conj()):
                            envelope = abs(state.reshape(10, 3)) * [8, 1, 8]
                            score = (
                                5
                                + np.linalg.norm(envelope.sum(axis=1)) ** 2
                                / np.linalg.norm(envelope) ** 2
                            )
                            self.assertGreater(
                                score, arm["all_wait"]["score_lower_x1e6"] / 1e6
                            )
                            if not p:
                                sites = [
                                    [j for j in range(10) if j != h] for h in range(10)
                                ]
                                charges = profile(
                                    p, sites, abs(state.reshape(10, 3)) ** 2
                                )
                                signed = np.array(charges["shells"]) * [
                                    1,
                                    1,
                                    -1,
                                    -1,
                                    -1,
                                    -1,
                                ]
                                self.assertTrue(
                                    np.all(
                                        signed
                                        > np.array(
                                            arm["all_wait"]["signed_shell_margin_x1e8"]
                                        )
                                        / 1e8
                                    )
                                )
                        for point in ranks @ delta:
                            self.enclosed(point, band, 6)
                    # A recorded hole makes both kicks equivalent.
                    for j in range(10):
                        left = np.where(np.arange(30) // 3 == j, launched, 0)
                        np.testing.assert_allclose(
                            abs(prop @ left),
                            abs(prop @ left.conj()),
                            atol=1e-12,
                            rtol=0,
                        )

    def test_hand_and_gap_controls(self):
        for row in self.data["readings"]:
            for pulse in row["N"]["pulses"]:
                for i, sign in enumerate([1, -1]):
                    phase = np.exp(2j * sign * pulse["multiple"] * np.arctan(1 / 20))
                    lr = abs(1 + 1j * phase) ** 2 / 4 - abs(phase + 1j) ** 2 / 4
                    self.assertAlmostEqual(lr, pulse["hand_left_minus_right"][i], 9)
            for i in (0, 1):
                prices = []
                for tag in "NP":
                    pulse = row[tag]["pulses"][i]
                    a, b = (
                        np.array(pulse["vacancy_left_minus_right_x1e10"]).sum(axis=0)
                        / 1e10
                    )
                    s = pulse["hand_left_minus_right"][1]
                    prices.append(((a - 9e-5) / (s + 1e-5), (b + 9e-5) / (s - 1e-5)))
                self.assertGreater(prices[1][0], prices[0][1])
            a2 = row["electric_duty_twice"]
            extra = Fraction(row["wide_positive_extra"])
            wide = (r.app.finite(1, a2, 0) + r.app.finite(1, a2, -6)) // 2
            normal, _ = r.balance.average(1, a2)
            self.assertTrue(
                np.array_equal(
                    wide - normal, int(extra * r.app.D) * np.eye(30, dtype=int)
                )
            )
            self.assertNotEqual(
                row["P"]["full_curvature_x1e12"], row["N"]["full_curvature_x1e12"]
            )
            self.assertGreater(min(sum(row["least_rank_margin_x1e6"], [])), 6000)
        self.assertTrue(
            np.array_equal(r.balance.average(1, 0)[0], r.balance.average(0, 0)[0])
        )


if __name__ == "__main__":
    unittest.main()
