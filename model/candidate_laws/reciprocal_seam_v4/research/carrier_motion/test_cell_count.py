"""Independent ordered transfer, finite lattice and error tests."""

import json
from itertools import combinations

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from . import cell_count as c


def test_open_emission_and_closed_return():
    t = np.asarray(json.loads((c.ROOT / "axis_charge.json").read_text())["transfer"])
    p = t[0, 1]
    travel = np.argmax(
        np.array([np.linalg.matrix_power(t, j) > 0 for j in range(4)]), axis=0
    )
    assert np.all(travel[6, 1:4] == 1)
    assert travel[1:4, 6].tolist() == [2, 1, 2]
    slots = [
        [
            (k, i + 1)
            for k in range(5)
            for i in range(1, 4)
            if k > left + travel[6, i] and k + travel[i, 6] <= 4
        ]
        for left in (1, 0)
    ]
    assert slots == [[(3, 3)], [(2, 2), (2, 3), (2, 4), (3, 3)]]
    paths = np.einsum("ab,bc,cd,de->abcde", t, t, t, t) / 7
    assert paths.sum() == pytest.approx(1)
    _, _, got = c.counts(paths)
    np.testing.assert_allclose(got, c.exposure(p), atol=1e-14, rtol=0)


def test_volume_and_disjoint_interiors():
    # Integer coordinates in units of the three independent measured steps.
    x = np.array(
        [[-1, 0, 0], [0, 0, 0], [0, 1, 0], [1, 1, 0], [1, 1, 1], [2, 1, 1], [0, 1, -1]]
    )
    for pane in json.loads((c.ROOT / "axis_bulk.json").read_text())["panels"]:
        steps = np.asarray(pane["ruler"]["step"])
        points = np.asarray(pane["ruler"]["points"])
        np.testing.assert_allclose(x @ steps[[0, 1, 3]] + points[1], points, atol=1e-12)
    assert np.array_equal(2 * x[3], x[5] + x[6])
    for target, vol in [(c.CELLS, 3), (c.OTHER, 4)]:
        full = [*target.values(), "1235"]
        if target == c.CELLS:
            full.append("2456")
        hull = [x[[int(i) - 1 for i in word]] for word in full]
        for left, right in combinations(hull, 2):
            assert separated(left, right)
        sizes = [abs(round(np.linalg.det(p[1:] - p[0]))) for p in hull]
        assert sum(sizes[:3]) == vol
        assert sum(sizes) == 5 == round(6 * ConvexHull(x).volume)


def separated(left, right):
    for cloud in (left, right):
        for i, j, k in combinations(cloud, 3):
            n = np.cross(i - j, i - k)
            a, b = left @ n, right @ n
            if min(a) >= max(b) or min(b) >= max(a):
                return True
    return False


def test_two_launches():
    q = c.report()
    saved = json.loads((c.ROOT / "cell_count.json").read_text())
    assert q["source"] == saved["source"]
    for name, a in q["arms"].items():
        assert a["inferred_volume"] == pytest.approx(q["total_target"], abs=1e-12)
        assert a["uncorrected_growth_in_reference_cells"] == pytest.approx(1, abs=1e-12)
        np.testing.assert_allclose(
            a["raw_given_start"],
            saved["arms"][name]["raw_given_start"],
            atol=1e-12,
            rtol=0,
        )
    assert q["response_error_factor"] < 308
    assert q["other_target"] - q["total_target"] == pytest.approx(
        q["reference"], abs=1e-12
    )
