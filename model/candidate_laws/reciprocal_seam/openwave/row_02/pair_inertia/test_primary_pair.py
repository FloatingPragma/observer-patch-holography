import copy
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.pair_inertia import primary as p


class PrimaryPairTests(unittest.TestCase):
    def test_native_facing_slots_at_the_level_202_formation(self):
        source = p.centroid(16, 1431127786)
        partner = p.centroid(16, 1431127797)
        # Direction bytes at these two stations in the native tile.
        self.assertEqual(p.native_neighbor(*source, 18, 0), partner)
        self.assertEqual(p.native_neighbor(*partner, 36, 2), source)
        self.assertNotEqual(p.native_neighbor(*source, 18, 1), partner)
        self.assertIsNone(p.native_neighbor(*source, 19, 0))

    def test_equal_load_channel_and_exact_alternating_control(self):
        np.testing.assert_array_equal(p.ordinary(), p.I4)
        _, state = p.lowest_pair_state(18, 9)
        for j in range(18):
            reduced = p.reduced(state, j)
            np.testing.assert_allclose(reduced, np.diag([15, 1, 1, 1])/18, atol=1e-13)
            result = p.response(reduced, p.SWAP)
            self.assertAlmostEqual(result["joint_return"], 64/81)
            self.assertAlmostEqual(result["both_stocks_exchanged_target"], 1.)
            self.assertAlmostEqual(result["driven_target_with_independent_stock"], (15**3+3)/18**3)

    def test_direct_global_packet_against_each_seam_reduction(self):
        _, a = p.lowest_pair_state(18, 9)
        _, b = p.lowest_pair_state(18, 8)
        psi = (a+b)/np.sqrt(2)
        words = p.pair_basis(18)
        index = {q:i for i,q in enumerate(words)}
        for left in range(2, 18, 3):
            right = (left+1)%18
            swap = {left:right, right:left}
            permutation = [index[tuple(sorted(swap.get(x,x) for x in word))] for word in words]
            weight = np.array([right in word for word in words])
            evolved = ((1-1j)*psi + (1+1j)*psi[permutation])/2
            out = p.response(p.reduced(psi,left), p.I4-(1+1j)*p.ODD)
            self.assertAlmostEqual(np.sum((abs(evolved)**2-abs(psi)**2)*weight), out["right_down_change"])
            self.assertAlmostEqual(abs(np.vdot(psi,evolved))**2, out["joint_return"])
            self.assertAlmostEqual(abs(np.vdot(psi[permutation],evolved))**2,
                                   out["both_stocks_exchanged_target"])

    def test_source_words_and_declined_bookings(self):
        data = p.load(p.RECEIPT)
        self.assertTrue(p.matches(p.RECEIPT, {**data, "readings": p.read(data["sources"])}))
        logs = [edge for case in data["readings"]["matched_service_or_refusal"] for edge in case["contacts"]]
        declined = [e for e in logs if e["registered_equal_load_word_on_each_side"] == 53]
        self.assertEqual(len(logs), 36)
        self.assertEqual(len(declined), 2)
        self.assertTrue(all(e["exchange_if_enrolled"] == "ordinary" for e in declined))
        damaged = copy.deepcopy(data["sources"])
        damaged[0]["contacts"][0][0][2] += 1
        with self.assertRaisesRegex(ValueError, "addressed"):
            p.read(damaged)


if __name__ == "__main__":
    unittest.main()
