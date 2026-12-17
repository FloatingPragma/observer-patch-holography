"""Use the measured correlations without detector positions or clock labels."""

import json
from itertools import product

import numpy as np

from . import movement_rank as rank


def test_independent_matrix_extrema():
    saved = json.loads(rank.FILE.with_name("movement_rank.json").read_bytes())
    assert saved == rank.run()
    data = json.loads(rank.FILE.read_bytes())
    signs = np.array(list(product((-1, 1), repeat=12))).reshape(-1, 3, 4)
    for team, record in zip(saved["teams"], data["covariance"], strict=True):
        cov = np.array(record)
        root = np.sqrt(np.diag(cov))
        r = cov[4:, :4] / np.outer(root[4:], root[:4])
        np.testing.assert_allclose(
            np.array(team["normalized_lower"]) / rank.UNIT, r, atol=1.1e-12, rtol=0
        )
        for key, err in (("outer", 0.0005), ("inner", 0.0006)):
            # Invert raw endpoints in the opposite directions and compute
            # the determinant with a separate linear algebra implementation.
            diff = 1 / (r[1::2] + err * signs) - 1 / (r[::2] - err * signs)
            det = np.linalg.det((diff[:, :, :1] - diff[:, :, 1:]) / 2)
            limits = [int(x) / int(saved["denominator"]) for x in team[key]]
            np.testing.assert_allclose(
                [det.min(), det.max()], limits, rtol=0, atol=1e-12
            )
            assert (det.max() < 0) == (key == "outer")


def test_rank_uses_no_unmeasured_pairs():
    data = json.loads(rank.FILE.read_text(), parse_float=rank.Decimal)
    for table in data["covariance"]:
        full = rank.normalize(table)
        for i in range(10):
            for j in range(10):
                if i != j and (i < 4 or j >= 4):
                    table[i][j] = None
        assert rank.normalize(table) == full
        # Reverse one pair of endpoints. This reverses the determinant
        # without changing the rank or introducing a fitted orientation.
        full[0], full[1] = full[1], full[0]
        assert rank.extrema(full, rank.UNIT // 2000)[0] > 0
