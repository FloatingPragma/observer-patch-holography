import unittest

import numpy as np

from ..coupled_decode import decode_record
from .ballot import seed_from_ballot


class SealedBallotTests(unittest.TestCase):
    def test_public_cut_zero_and_cut_one(self):
        # First acquired pair with both ends in the first reporting frame of each region.
        cases = (
            (17, (28, 19, 194), 28, "0201020012090507020023001f0046b7ae3b9d6d435f", 2026120113),
            (28, (22, 31, 17), 17, "000102020405180701000300020088195a4ad8c3c7f7", 2026120113),
            (1430257842, (1430257797, 1430257843, 1430257854), 1430257843,
             "0001020105180507170016001800fe6131b9bbc30bb5", 2026120202),
            (1430257843, (1430257841, 1430257842, 1430257840), 1430257842,
             "0201020139120506000016001e0071b8387aba21a65d", 2026120202),
        )
        for owner, gateways, peer, cut_one_prefix, expected_seed in cases:
            row = bytes.fromhex(cut_one_prefix) + bytes([255]) * 26
            cut_zero = decode_record(row, schema={"row_bytes": 48}, round_cut=0)
            self.assertEqual(int(seed_from_ballot(owner, int(cut_zero["owner_ballot"]))), expected_seed)
            self.assertNotIn("formed_partner_slot", cut_zero)
            cut_one = decode_record(row, schema={"row_bytes": 48}, round_cut=1)
            self.assertEqual(gateways[cut_one["formed_partner_slot"]], peer)

    def test_full_word_range_and_modular_wraparound(self):
        mask = (1 << 64) - 1
        owners = np.array([[0, 1], [mask, mask - 1]], dtype=">u8")
        ballots = np.array([[0xb4d055fcf2cbbd7b, 0], [0x1530a8f4452503cf, 0xda26e52fa3730902]], dtype="<u8")
        owners.setflags(write=False)
        ballots.setflags(write=False)
        expected = np.array([[mask, mask], [mask - 1, 0]], dtype=np.uint64)
        np.testing.assert_array_equal(seed_from_ballot(owners, ballots), expected)
        self.assertEqual(seed_from_ballot(owners[:0], ballots[:0]).shape, (0, 2))
        self.assertNotEqual(int(seed_from_ballot(17, 0x5f436d9d3baeb747)), 2026120113)

    def test_reject_ambiguous_pairing_and_invalid_words(self):
        for owner, ballot in (([0, 1], [0]), (1, -1), (-1, 1), (False, 1), (1, 0.0), (0, 1 << 64)):
            with self.subTest(owner=owner, ballot=ballot), self.assertRaises(ValueError):
                seed_from_ballot(owner, ballot)
