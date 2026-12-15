"""Check the colour witness and compressed terminal effects."""

from itertools import combinations, permutations
import json

import numpy as np

from . import packed_colour as p


def test_exact_control():
    # Products of two determinants in the 90 balanced words.
    words = sorted(set(permutations((0, 0, 1, 1, 2, 2))))
    ranks = range(6)

    def sign(x):
        a, b, c = x
        return (b - a) * (c - a) * (c - b) // 2

    rows = np.array(
        [
            [
                sign(w[i] for i in cut) * sign(w[i] for i in ranks if i not in cut)
                for w in words
            ]
            for cut in combinations(ranks, 3)
            if 0 in cut
        ]
    )
    gram = rows @ rows.T
    np.testing.assert_array_equal(abs(gram), 24 * np.eye(10) + 12)
    assert np.linalg.matrix_rank(rows) == 5
    # Check the terminal yes-bit formula on every singlet using just
    # a single common name. Every other ray is equivalent on this space.
    x = np.array(words) == 0
    pairs = sum(
        (x[:, i] & x[:, j]).astype(int) for i, j in combinations(ranks, 2) if j >= 3
    )
    assert not x[:, :3].all(axis=1).any()
    score = 4 - 4 * pairs
    np.testing.assert_array_equal(
        36 * ((rows * score) @ rows.T), 36 * gram - np.outer(gram[0], gram[0])
    )


def test_receipt_and_margins():
    saved = json.loads(p.OUT.read_bytes())
    got = json.loads(json.dumps(p.report()))
    assert saved["homes"] == got["homes"]
    assert saved["manifest"] == got["manifest"]
    assert (
        saved["two_gaps_per_stop"]
        == got["two_gaps_per_stop"]
        == [0] * 23 + [41, 85, 85]
    )

    def lower(row):
        a, b, c, d = row
        z = (a + b) / 2
        return z - np.linalg.norm([a - z, c - z, d - z])

    for side, prices, floors in [
        ("N", 16, [(1.46, 1.34), (0.084, 0.016)]),
        ("P", 7, [(2.35, 2.21), (0.145, 0.099)]),
    ]:
        assert saved[side]["price"] == got[side]["price"] == prices
        for key, (b, j) in zip(("all_prices", "least"), floors, strict=True):
            for name, row in got[side][key].items():
                np.testing.assert_allclose(
                    row, saved[side][key][name], atol=500, rtol=0
                )
            layout, even, alt = (
                np.array(saved[side][key][k]) * 1e6 / p.SCALE
                for k in ("layout", "even", "alternating")
            )
            err = 4e-5  # four times 10^-11 per launch probability in ppm
            assert lower(layout) > b + err
            assert lower(even) > j + err
            assert lower(0.25 * layout - 9 * alt) > 9.25 * err
