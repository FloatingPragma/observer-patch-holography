"""Finite price and neutral-spacer comparisons with no switching."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from . import colour_guard as c
from . import gap_channel as g


def test_channel_from_first_five_colours():
    triples = [[0, i, j] for i, j in combinations(range(1, 6), 2)]
    det = np.column_stack([c.sign(t) * c.sign(c.complement(t)) for t in triples])
    assert np.linalg.matrix_rank(det) == 5
    hit = det[:, 0] != 0
    gram = det.T @ det
    assert gram[0, 0] == 36
    assert np.array_equal(
        36 * (4 * (det[hit].T @ det[hit]) - gram), 3 * np.outer(gram[:, 0], gram[:, 0])
    )
    # A crossed partition has identical sharp charges but a different score.
    assert np.all(abs(gram[0, 1:]) == 12)


def test_delayed_bound_and_matched_translations():
    data = g.report()
    here = Path(g.__file__).parent
    stored = json.loads((here / "gap_channel.json").read_bytes())
    ref = json.loads((here.parent / "row_14/selector.json").read_bytes())
    for key in data.keys() - {"N", "P"}:
        assert data[key] == stored[key]
        if key != "columns":
            assert data[key] == ref[key]
    assert g.u.cost_error() < 0.000121
    d_err = 0.0031 + 0.001
    b_err = 0.000121 + 0.0001
    size = data["unit"]
    for arm, comp, intercept, threshold, lo, hi in (
        ("N", 4, 3.09, 0.014, 0.77, 3.75),
        ("P", 5, 2.912, 0.022, 1.16, 4.62),
    ):
        item = data[arm]
        for k in item.keys() - {"moves"}:
            np.testing.assert_allclose(item[k], stored[arm][k], rtol=0, atol=5)
        assert item["layouts"] == (16 if comp == 4 else 32)
        assert item["dual_intercept"] / size > intercept + 1e-6
        assert abs(item["lowest_line"][0] - ref[arm]["target"][0]) < 5
        slope, dp, bp = g.TESTS[comp]
        assert np.all(np.array(item["full_gap_floor"]) / size > [dp, bp])
        ceiling = ref[arm]["upper"][0] / size + 0.001
        assert dp - d_err - ceiling > hi
        assert bp - b_err > threshold
        assert intercept + slope * (threshold - b_err) - d_err - ceiling > lo
        # A full split at every chosen date would require a delayed mean of one.
        assert item["max_score"] / size + b_err < (0.092 if comp == 4 else 0.129)
        assert list(item["moves"]) == list(stored[arm]["moves"])
        for sign, (opened, move) in zip((1, -1), item["moves"].items(), strict=True):
            for k, value in move.items():
                expected = stored[arm]["moves"][opened][k]
                if k == "closed":
                    assert expected == value
                else:
                    np.testing.assert_allclose(value, expected, rtol=0, atol=5)
            price, layout, split = (
                np.diff(np.array(move["open_close"])[::-1], axis=0)[0] / size
            )
            assert sign * price > 2 * d_err + 0.015
            assert min(layout, split) > 2 * b_err + 0.001
