from itertools import product
import json
from pathlib import Path

import numpy as np

from .__main__ import BANK, decode, gateways, public_word, spin_service


def test_complete_word_and_secret_errors():
    one = np.bincount([sum(word) for word in product((0, 1), repeat=BANK)], minlength=BANK + 1) / 2**BANK
    zero = np.eye(BANK + 1)[0]
    means = []
    for bit, key in product((0, 1), repeat=2):
        expected = np.stack([p * (one if (int(i > 0) ^ key) else zero)
                             for i, p in enumerate(one if bit else zero)])
        np.testing.assert_allclose(public_word(bit, key), expected, atol=1e-15)
        means.append(decode(expected, bit, key))
    assert np.mean([m["both_legs"] for m in means]) == (1 - 2**(-BANK - 1))**2
    assert np.mean([m["home_private_key"] for m in means]) > np.mean([m["both_legs"] for m in means])


def test_reported_gateway_holds_through_both_directions_and_actual_tape():
    boards = gateways()
    assert [b["antipodal"] for b in boards] == [8, 64, 308]
    for board in boards:
        labels = tuple(v % 12 for v in board["first_antipodal"])
        for edge in (labels, labels[::-1]):
            for s in (0, 0.173, 1.31, np.sqrt(2)):
                np.testing.assert_array_equal(sum(spin_service(edge, s, False)), np.eye(6))
            assert np.linalg.norm(sum(spin_service(edge, 1, True)) - np.eye(6)) > 0.1
    data = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in data["labs"]:
        for trial in lab["individual_antipodal_round_trips"]:
            for leg in trial["legs"]:
                aa, bb, ab = leg["swap_plus_aa_bb_ab"]
                phi = np.clip(2 * (aa + bb - 2*ab) / BANK, 0, 2)
                assert abs(np.sqrt(phi) - leg["published_s"]) < 1e-12
                assert leg["received_bit"] == int(phi > 0)
            assert trial["home_terminal_spin"] == 1
