"""Test the half-swap comparison on all 42 columns and both unit directions."""

from math import log
import json

import numpy as np

from . import traffic_units as t


def test_counter_vs_one_classical_lottery():
    n = t.units.n
    w, words, *_ = n.basis()
    for end, (site, other) in enumerate(("GD", "BC")):
        count = np.sum(
            words[:, [n.LABELS.index(x) for x in n.REGIONS[end]]] == 2, axis=1
        )
        moved = (
            count
            - (words[:, n.LABELS.index(site)] == 2)
            + (words[:, n.LABELS.index(other)] == 2)
        )
        seen = set()
        for ((a,), (b,)), (real, imag) in t.joints.pieces((end,), (5,)):
            seen.add((a, b))
            weights = (count == a) * ((moved == b).astype(int) + int(a == b))
            assert not imag.any()
            np.testing.assert_array_equal(real, 128 * (w.T @ (weights[:, None] * w)))
        assert seen == {(i, j) for i in range(4) for j in range(4) if abs(i - j) <= 1}


def test_all_poolings_and_scales():
    assert len(set(t.labels(4))) == 15 and len(set(t.labels(3))) == 5
    report = t.report()
    saved = json.loads(t.OUT.read_text())
    assert report["manifest_sha256"] == saved["manifest_sha256"]
    assert report["step"] == saved["step"] == "1/6000"
    for name, result in report["ends"].items():
        for key, value in result.items():
            np.testing.assert_allclose(
                value, saved["ends"][name][key], atol=2e-10, rtol=0
            )
        assert result["count_min_abs_wedge"] > 0.0006
        assert result["flux_B_binary_range"][1] < -0.195
        assert result["flux_only"][2] < 0
        assert result["flux_B_binary_range"][1] / 6000 < -0.0000325
        initial = [0.0] * 4
        initial[0 if name == "GHI" else 2] = log(3) / 2
        np.testing.assert_allclose(result["initial_count"], initial, atol=1e-10, rtol=0)
