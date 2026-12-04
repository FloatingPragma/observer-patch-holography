import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.current import (
    branches, detector, oriented,
)


class TwoCurrentTest(unittest.TestCase):
    def test_shared_guard_predicts_all_nine_current_bins(self):
        joint = detector([6, 5, 5, 6])
        self.assertEqual(joint["joint_current_e"], [
            ["3/44", "1/8", "5/88"],
            ["1/8", "1/4", "1/8"],
            ["5/88", "1/8", "3/44"],
        ])
        self.assertEqual(joint["second_current_given_first_minus_zero_plus"][2],
                         ["5/22", "1/2", "3/11"])
        self.assertEqual(joint["second_current_given_first_minus_zero_plus"][1],
                         ["1/4", "1/2", "1/4"])
        self.assertEqual(joint["magnitudes_00_01_10_11"], ["1/4"] * 4)

    def test_reverse_one_head_and_locked_controls(self):
        for w, positive, negative in [([6, 5, 5, 6], "1/44", "-1/44"),
                                      ([1, 0, 0, 1], "1/4", "-1/4"),
                                      ([1, 1, 1, 1], "0", "0")]:
            normal = detector(w)
            reverse = detector(oriented(w, [0, 1]))
            self.assertEqual(normal["covariance_e_squared"], positive)
            self.assertEqual(reverse["covariance_e_squared"], negative)
            self.assertEqual(reverse["joint_current_e"], [row[::-1] for row in normal["joint_current_e"]])
            self.assertEqual(normal["released_left_charge_probabilities_mm_m0_0m_00"], ["1/4"] * 4)

    def test_zero_transfer_has_two_distinguishable_charge_origins(self):
        for bit, expected in ((0, 0), (1, -1)):
            dark = [(charge, coin) for delta, charge, coin, _ in branches(bit, 11) if not delta]
            self.assertEqual(sorted(dark), [(expected, 0), (expected, 1)])


if __name__ == "__main__":
    unittest.main()
