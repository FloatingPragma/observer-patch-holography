"""Algebra, sharing controls, and archived two-write detector comparisons."""

from hashlib import sha256
import json
from math import sqrt

import numpy as np
from scipy.stats import norm

from . import cone


def test_turn_and_error():
    # Each column of the detector response is independently checkable.
    for u in (-1, 1):
        expected = []
        for raw in np.eye(4):
            a, b, c, d = raw
            old = 0.4 * b - 0.6 * d
            new = (
                0.4 * ((a + 1j * b) * np.exp(-1j * u / 9)).imag
                - 0.6 * ((c + 1j * d) * np.exp(1j * u / 6)).imag
            )
            expected.append(u * (old - new))
        for check in (False, True):
            for i, row in enumerate(np.eye(4)):
                value, se = cone.contrast(row[None, :], np.array([u]), check)
                np.testing.assert_allclose(value, expected[i], atol=1e-15)
                np.testing.assert_allclose(
                    se**2, 3 * np.dot(expected, expected), atol=1e-15
                )


def test_duplicates_and_signs():
    # Two possible sources at the same corner. The first has priority.
    # The two terms from edge 7 carry one sign and cancel.
    candidates = [(7, 9, -1), (7, 4, 1), (2, 9, 1)]
    events = {7: [np.array([1])], 2: [np.array([1, 3])]}
    for check in (False, True):
        x = cone.exposures(candidates, events, 0, check)
        assert x.tolist() == [[1, 4, 7, 1], [1, 9, 7, -1], [3, 9, 2, 1]]
        assert cone.control(np.array([2, -2, 3]), x[:, 0], x[:, 2], check) == 1.0
        assert cone.control(np.array([2, -2, 0]), x[:, 0], x[:, 2], check) == 0.0


def test_cone_report():
    data = json.loads((cone.HERE / "cone.json").read_bytes())
    manifest, fits = cone.coordinates()
    assert data["manifest"] == manifest
    assert data["plan"] == sha256((cone.HERE / "CONE_PLAN.md").read_bytes()).hexdigest()
    assert (
        data["extension"]
        == sha256((cone.BASE / "extension.json").read_bytes()).hexdigest()
    )
    assert data["max_difference"] < 1e-10
    assert data["ordered"] == 9120 and len(data["pairs"]) == 644
    assert abs(data["gaussian"] - norm.isf(cone.ALPHA / 2)) < 1e-9
    assert sum(r[4] > 0 for r in data["pairs"]) == 633
    assert (
        sum(r[4] > 0 and abs(r[6]) > data["gaussian"] * r[7] for r in data["pairs"])
        == 13
    )
    far = set()
    for a, b, left, right, count, _, mean, se, even, control in data["pairs"]:
        assert [left, right] == cone.distances(fits, a, b)
        assert left <= (2 * cone.UNIT) ** 2
        assert even and abs(control) < data["control"]
        if right > (2 * cone.UNIT) ** 2:
            far.add((a, b))
            assert count and abs(mean) < se * data["gaussian"]
    assert len(far) == 18
    g = data["groups"]
    assert g["2_plane"]["odd"] == 0
    assert g["2_space"] == g["2_space_only"]
    assert g["2_space"]["after900"] == 0
    assert all(abs(r["control"] or 0.0) < data["control"] for r in g.values())
    assert all(
        g[k]["change"] > data["gaussian"] * g[k]["se"]
        for k in ("1_space", "1_plane", "2_space")
    )
    assert abs(g["3_space"]["change"]) < data["gaussian"] * g["3_space"]["se"]
    assert len({tuple(r[:2]) for r in data["far"]}) == g["2_space"]["odd"] == 81
    for t, v, a, b, e, u, *raw in data["far"]:
        assert 2 <= t <= 900 and (a, b) in far and u in (-1, 1)
    x = np.asarray(data["far"])
    mean, se = cone.contrast(x[:, 6:], x[:, 5], True)
    np.testing.assert_allclose([mean, se], [g["2_space"]["change"], g["2_space"]["se"]])
    w = data["witness"]
    left, right = cone.distances(fits, w["origin"], w["reporter"])
    assert w["squared"] == [left, right]
    assert sqrt(right) / cone.UNIT > 3 and sqrt(left) / cone.UNIT < 1
