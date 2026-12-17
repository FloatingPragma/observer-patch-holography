"""Seed-free route, load compression, substitution and held checks on the law."""

import json
from collections import Counter
from fractions import Fraction as R
from itertools import product
from types import SimpleNamespace

import numpy as np
import pytest

from ... import dynamics
from ..world.frames import frames, recover
from ..world.records import tables
from . import selector as s

GOOD = R(219, 8192)


def test_observer_local_selector_and_all_views():
    order, versions, loads = s.records()
    route = s.select(order, versions)
    assert list(route) == [1597150000 + i for i in (1118, 1119, 1117, 1114, 1115, 1161)]
    assert len(versions) == 22
    c, a, f, h, t, x = route
    assert [loads[k] for k in route] == [2, 1, 2, 0, 1, 1]
    assert order[a] == [(19, c), (20, f)] and order[f] == [(20, a), (43, h)]
    assert order[h] == [(5, t), (41, x), (43, f)]
    assert [r for r, _ in order[c]] == [6, 15, 19]
    # T and both earlier partners arrive at those comparisons as initial singles.
    assert order[t][-1] == (5, h)
    assert all(order[k][0] == (r, t) and loads[k] == 1 for r, k in order[t][:-1])
    _, charts = tables()
    for chart, receiver, view in frames()[1]:
        _, anchors = charts[chart // 2]
        restored = (
            recover(
                np.array([view[k] for k in order]),
                np.array([versions[k][receiver] for k in order]),
                receiver < 4,
                1 + chart % 2,
            )
            + anchors[receiver]
        )
        predicted = np.abs(restored[:, None, :] - anchors).max(axis=2)
        recovered = dict(zip(order, predicted.tolist(), strict=True))
        assert recovered == versions and s.select(order, recovered) == route
    # Reverse address ranks and permute dictionary order. Only local order matters.
    ids = dict(zip(order, range(len(order), 0, -1), strict=True))
    renamed = {
        ids[k]: [(r, ids.get(j, 1000 + j)) for r, j in order[k]]
        for k in reversed(order)
    }
    assert s.select(renamed, {ids[k]: v for k, v in versions.items()}) == tuple(
        ids[k] for k in route
    )


def test_only_neighbours_and_ranks_needed_from_panel_file(monkeypatch):
    expected = s.report()
    homes = json.loads(s.PANEL.read_bytes())["homes"]
    stripped = {
        k: {"neighbors": row["neighbors"], "row24": "00" * 8 + row["row24"][16:28]}
        for k, row in homes.items()
    }
    raw = json.dumps({"homes": stripped}).encode()
    monkeypatch.setattr(s, "PANEL", SimpleNamespace(read_bytes=lambda: raw))
    assert s.report() == expected


def test_native_compression_of_all_sharp_inputs():
    for x, y in product(range(7), repeat=2):
        i, j = (
            [0, 10, s.DOUBLE][dynamics.LOADS[x]],
            [0, 20, s.DOUBLE][dynamics.LOADS[y]],
        )
        actual = Counter()
        for term in dynamics.write(x, y):
            if abs(dynamics.LOADS[x] - dynamics.LOADS[y]) == 2:
                assert {term.left, term.right} == {4, 5}
                key = s.STRICT, s.STRICT
            elif (term.left, term.right) == (x, y):
                key = i, j
            else:
                assert (term.left, term.right) == (y, x)
                key = j, i
            actual[key] += abs(term.amplitude) ** 2
        assert dict(actual) == pytest.approx(
            {k: v / 2 for k, v in Counter(s.turns(i, j)).items()}, abs=1e-14, rel=0
        )


def test_every_load_path_and_replacement():
    order, versions, loads = s.records()
    route = s.select(order, versions)
    _c, a, _f, _h, t, x = route
    edges = s.predecessors(order, route[:4])
    assert len(edges) == 23 and {k for _, u, v in edges for k in (u, v)} == set(order)
    hits = s.audit(route, edges, loads)
    assert hits == {
        (1, t, a): GOOD,
        (0, x, a): R(63, 8192),
        (0, s.STRICT, a): R(23, 8192),
        (0, 1597151160, a): R(21, 16384),
        (0, 1597151162, a): R(7, 16384),
    }
    assert sum(hits.values()) == R(319, 8192)
    # Independent count at X. 1166 arrives empty with probability 7/8.
    x_before = 1 - R(7, 8) / 2
    x_single = x_before * R(7, 8) + (1 - x_before) / 2
    assert x_single == R(91, 128)
    assert (1 + x_single) / 64 == GOOD
    # Break the upstream equality guard at T's first visit.
    changed = loads | {order[t][0][1]: 0}
    with pytest.raises(ValueError, match="prior custody"):
        s.audit(route, edges, changed)


def test_visible_weight_cannot_exceed_the_panel_guard():
    # Both rates alone fit the panel. Their inferred visible weight does not.
    rates = GOOD / 4, 7 * GOOD / 8
    assert s.calibrate(*rates)[:2] == (R(1, 8), 2 * GOOD)
    with pytest.raises(ValueError, match="Excess visible"):
        s.calibrate(*rates, guard=GOOD)
    assert s.calibrate(GOOD / 4, 3 * GOOD / 4, guard=GOOD)[1] == GOOD
    with pytest.raises(ValueError, match="Invalid guard"):
        s.calibrate(*rates, guard=2)


def test_local_clock_blind_calibration_and_copy():
    order, versions, _ = s.records()
    path = s.select(order, versions)
    for a, t in product((1, 2, 3), repeat=2):
        for n in (0, 1, 2, 3, 4, 37, 1026):
            p = s.change(path, a, t, n)
            assert abs(p - (a != t) * (0, 0.5, 1, 0.5)[n % 4]) < 3e-12
            if 0 < n <= 4:
                assert abs(s.change(path, a, t, n, True) - (a != t) / 2) < 3e-12
    with pytest.raises(ValueError, match="positive"):
        s.change(path, 2, 5, 1)
    with pytest.raises(ValueError, match="Blind"):
        s.calibrate(0, 0)
    # The same first rate on a different homogeneous exchange and contrast.
    assert s.calibrate(GOOD / 4, GOOD / 2) == (R(1, 2), GOOD / 2, GOOD / 4, 0)
    assert s.calibrate(GOOD / 4, 3 * GOOD / 4) == (R(1, 4), GOOD, GOOD, 3 * GOOD / 4)
    for u, v in product((-1, 1), repeat=2):
        r, eps = GOOD / 4, GOOD / 100
        estimate, *_ = s.calibrate(r + u * eps, 2 * r + v * eps)
        assert abs(estimate - R(1, 2)) <= 3 * eps / (4 * (r - eps))
    trial = s.report()["blind_half_example"]
    assert trial["all_starts_A_changed"] == pytest.approx(
        [0, float(GOOD / 4), float(GOOD / 2), float(GOOD / 4), 0], abs=1e-12, rel=0
    )
    assert trial["copied_at_one_read_at_two"] == pytest.approx(
        float(GOOD / 4), abs=1e-12, rel=0
    )
    assert trial["inferred_transfer_weight_and_held_rates"] == pytest.approx(
        [0.5, float(GOOD / 2), float(GOOD / 4), 0], abs=1e-12, rel=0
    )
