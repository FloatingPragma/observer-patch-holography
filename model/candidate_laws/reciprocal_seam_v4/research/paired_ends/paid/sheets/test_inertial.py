"""Check the affine comparison using reception brackets and independent planar witnesses."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import permutations
from math import hypot

import numpy as np
import pytest

from . import inertial as i


def test_replay_and_every_deletion():
    data = i.read()
    assert data["minimum_spatial_dimension"] == 3 and data["volume_change_sign"] is None
    _, panel, _ = i.volume_glue.records()
    assert data["affine_bound"]["near_counts"] == [5279, 9279, 13279]
    assert data["affine_bound"]["far_counts"] == [1552, 5552, 9552]
    assert F(data["affine_bound"]["cosine_above"]) > F(501, 1000)
    # Check every directed threshold at the two adjacent receiving events,
    # including sends close enough to the end that the arrival is censored.
    for drop in (0, 2, 3, 4, "X"):
        points = i.planar(drop)
        assert set(points) == {0, 2, 3, 4, "X"}-{drop}
        for source, target in permutations(points, 2):
            distance = hypot(*(a-b for a, b in zip(points[source], points[target], strict=True)))
            if target == "X":
                assert distance > 3000000
                continue
            end = panel["productive_ticks"][target]
            if source == "X":
                launch = np.array([3000])
                first = np.array([panel["extra_home"]["arrivals"][target]])
            else:
                launch = np.arange(panel["productive_ticks"][source]+1)
                first = launch+panel["direct_records"][source][target]
            assert np.all((np.minimum(end, first-1)-launch)*1000 < distance)
            assert np.all(((first-launch)*1000 >= distance) | (first > end))


def test_each_bracket_matters():
    _, original, _ = i.volume_glue.records()
    for path, key, value in ((("direct_records", 2), 3, 1),
                             (("extra_home", "arrivals"), 3, 9279),
                             (("productive_ticks",), 2, 13278),
                             (("productive_ticks",), 4, 9551),
                             (("productive_ticks",), 0, 13279)):
        panel = deepcopy(original)
        v = panel
        for part in path:
            v = v[part]
        v[key] = value
        with pytest.raises(ValueError):
            i.constants(panel)


def test_all_seven_can_move_relative_to_one_another():
    # Keep C's chart. Give each other receiver a different constant
    # velocity and tick size. Verify exact integer causal boundaries.
    _, panel, _ = i.volume_glue.records()
    scale = 10**9
    ticks = panel["productive_ticks"]
    paths = []
    for j, p in enumerate(i.order.SPACE):
        n = np.arange(ticks[j]+1, dtype=np.int64)
        time = n*(scale+j)
        position = np.array(p)*10**6+n[:, None]*np.array([j, -j, j])
        paths.append((time, position))
    # Bound coordinate changes in the Euclidean norm by their one-norm.
    # This avoids squaring large fixed-point coordinates.
    for left, right in permutations(range(7), 2):
        t, x = paths[left]
        s, y = paths[right]
        d = panel["direct_records"][left][right]
        sq = sum(int(a-b)**2 for a, b in zip(x[0], y[0], strict=True))
        for lag in (d-1, d):
            n = min(len(t), len(s)-lag)
            error = np.abs((x[:n]-x[0])-(y[lag:lag+n]-y[0])).sum(axis=1)
            elapsed = s[lag:lag+n]-t[:n]
            if lag == d:
                assert int(min(elapsed-error)) > 0
                assert int(min(elapsed-error))**2 >= sq
            else:
                assert int(max(elapsed+error))**2 < sq
    for j, (time, pos) in enumerate(paths):
        m = panel["extra_home"]["arrivals"][j]
        sq = sum((int(a)-10**6*b)**2 for a, b in zip(pos[0], i.order.HOME, strict=True))
        assert (scale*3000)**2 < sq
        for n in (m-1, m):
            e = int(abs(pos[n]-pos[0]).sum())
            elapsed = int(time[n])-scale*3000
            assert elapsed > e
            assert (elapsed+e)**2 < sq if n < m else (elapsed-e)**2 >= sq
