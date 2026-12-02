"""Hostile checks for the two-site phase meter, including native-path mutations."""
import unittest
from unittest.mock import patch

import numpy as np

from . import reservoir_phase as meter


class PhaseAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, cls.heralds = meter.source()
        cls.write = meter.path_embedding()
        cls.ref = -1j*meter.EYE

    def panels(self, home, peer, law="coherent"):
        return meter.read_law(self.write, self.heralds, home, peer, self.ref, law)

    def test_native_write_with_weak_dependent_coin_phase_fails(self):
        original = meter.charged_write

        def altered(left, right):
            column = original(left, right)
            if (left, right) == (meter.WEAK_DOWN, meter.VACANT):
                return {label: (-amplitude if label[2] == meter.VACANT else amplitude)
                        for label, amplitude in column.items()}
            return column

        with patch.object(meter, "charged_write", altered), self.assertRaisesRegex(ValueError, "blank projection"):
            meter.path_embedding()

    def test_distinguishes_complex_conjugates(self):
        # Both histories have the same unreferenced clean-return probabilities,
        # even with the sign labels intact. Their imaginary quadratures differ.
        phase = np.diag([1, 1j])
        one = self.panels(meter.EYE, phase)
        other = self.panels(meter.EYE, phase.conj())
        np.testing.assert_allclose(one[:, 0], other[:, 0], atol=1e-14)
        self.assertGreater(np.max(np.abs(one[:, 1]-other[:, 1])), .49)
        np.testing.assert_allclose(meter.decode(one), phase, atol=1e-14)
        np.testing.assert_allclose(meter.decode(other), phase.conj(), atol=1e-14)

    def test_every_joint_drive_against_a_two_stock_singlet(self):
        singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
        turns = meter.calibrated_turns()[0][::2]
        for u in turns:
            for v in turns:
                joint = self.panels(u, v)
                for setting, phase in enumerate((1, -1j)):
                    for blank, relative_sign in enumerate((-1, 1)):
                        branch = (np.kron((u + relative_sign*phase*v)/2, meter.EYE) @ singlet).reshape(2, 2)
                        for axis, pauli in enumerate(meter.PAULI):
                            for sign, index in ((-1, 0), (1, 2)):
                                projector = (meter.EYE + sign*pauli)/2
                                probability = np.linalg.norm(branch @ projector.T)**2
                                self.assertAlmostEqual(joint[axis, setting, index, blank], probability, delta=1e-13)
                            self.assertEqual(joint[axis, setting, 1, blank], 0)

    def test_complete_record_quotient(self):
        # Noncommuting gates test both side and order of the invisible common action.
        x, y, z = meter.PAULI
        home, peer = (meter.EYE+1j*x)/np.sqrt(2), (meter.EYE+1j*z)/np.sqrt(2)
        common = (meter.EYE+1j*y)/np.sqrt(2)
        original = self.panels(home, peer)
        np.testing.assert_allclose(original, self.panels(common@home, common@peer), atol=1e-14)
        right_action = self.panels(home@common, peer@common)
        self.assertGreater(np.max(np.abs(original-right_action)), .1)
        np.testing.assert_allclose(meter.decode(original), home.conj().T@peer, atol=1e-14)

    def test_loss_of_which_path_coherence_is_detected(self):
        full = self.panels(meter.EYE, meter.EYE, "coherent")
        copied = self.panels(meter.EYE, meter.EYE, "coin_copy")
        parked = self.panels(meter.EYE, meter.EYE, "parked")
        for panel, expected in ((full, (1, .5)), (copied, (.5, .5)), (parked, (1, 1))):
            np.testing.assert_allclose(panel[:, :, 1, :], 0, atol=1e-14)
            np.testing.assert_allclose(panel[2, :, :, 1].sum(axis=1), expected, atol=1e-14)

    def test_rejects_bad_instruments_and_incomplete_histograms(self):
        with self.assertRaisesRegex(ValueError, "must be unitary"):
            self.panels(.5*meter.EYE, meter.EYE)
        panel = self.panels(meter.EYE, meter.EYE)
        for bad in (panel[..., 1], np.zeros_like(panel), np.full_like(panel, np.nan)):
            with self.subTest(shape=bad.shape), self.assertRaisesRegex(ValueError, "joint probabilities"):
                meter.decode(bad)


if __name__ == "__main__":
    unittest.main()
