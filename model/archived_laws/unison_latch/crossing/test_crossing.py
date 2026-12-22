"""Opposite moving hands, two disjoint phase comparisons each."""

import json
import numpy as np
import pytest
from . import forecast as F, read


def test_thresholds():
    actual = read.read()
    saved = json.loads((F.HERE / "read.json").read_bytes())
    assert actual["receipt"] == saved["receipt"]
    assert (actual["settlements"], actual["writes"], actual["receipts"]) == (
        270,
        1080,
        5400,
    )
    for row in actual["trials"]:
        assert row["full_ok"] and not row["short_ok"]
        assert row["interval"][1] - row["interval"][0] == read.BIN
    for v in actual["native"].values():
        assert v["ok"]
    for site in ("8", "18"):
        lo, hi = actual["durations"][site]
        assert lo <= 1 <= hi and hi - lo < 0.000031
        assert [lo, hi] == pytest.approx(saved["durations"][site], abs=1e-11, rel=0)
    assert actual["min_peak"] > 1.762
    assert actual["conditional_compactness"] > 0.678
    assert actual["unit_lapse_max_chord"] < 0.00444


def test_curves_against_direct_joint_projection():
    info, t, _ = F.delivery()
    pair = F.bases(info, t)
    for loss in (-0.7, 0, 0.01, 0.85):

        def hand(q):
            a, b, d = q.T
            triplet = (
                np.sqrt(F.W) * a + np.sqrt(1 - F.W) * np.exp(1j * loss * F.ANGLE) * b
            )
            return np.column_stack((triplet, np.exp(1j * loss * F.BEAT) * d))

        m = hand(pair[0]) @ (np.array([[1, 1], [1, -1]]) / 2) @ hand(pair[1]).T
        for mode in F.MODES:
            for j in F.SHIFTS:
                left, right, site, _ = F.settings(pair, mode, j)
                x = left.conj() @ m
                p = float(np.linalg.norm(x) ** 2)
                if site == 18:
                    p = abs(x @ right.conj()) ** 2 / p
                assert p == pytest.approx(F.probability(mode, j, loss), abs=1e-12)
