"""Geometry tests use the published contact bearings only."""

from copy import deepcopy
import json
from math import log, sqrt

import numpy as np
import pytest

from model.candidate_laws.duet import candidate as duet

from . import (
    echo,
    face_trial,
    flight,
    rim_bounds as bounds,
    rim_field as field,
    rim_read as read,
    rim_replay as replay,
    rim_score as score,
    rim_trial as trial,
)


@pytest.mark.parametrize("shared", [False, True])
def test_integer_hit_enclosures_and_geometric_exclusion(shared):
    lower = bounds.lower_hits(shared)
    scale = bounds.SCALE
    y = field.hit(shared)
    assert np.min(y - lower / scale) > 0
    assert np.max(y - lower / scale) < 1e-6
    x, z = bounds.enclose(shared)
    assert x < 0.305 and z > 0.135
    profile = field.profile(shared)
    assert field.warp_ratio(profile, 1, 3) > 0.008
    assert field.warp_ratio(profile, 1, 2) < 0
    # In the flat ball the first inequality goes the other way.
    assert field.warp_ratio({s: field.round_field(s, 0) for s in (1, 3)}, 1, 3) < 0
    summary = field.distinguish(shared)
    assert summary["first"] == 75
    assert summary["first_two"] > 0.004 and summary["centre"] > 0.007


def test_boundary_response_and_round_predictions():
    for s in range(1, 5):
        x = sqrt(field.SQUARES[s])
        np.testing.assert_allclose(field.round_field(s, 0), [x, x * x], atol=1e-14)
        # Closed form for regular degree one on the hemisphere.
        np.testing.assert_allclose(
            field.round_field(s, 1)[0],
            2 * (np.arcsin(x) - x * sqrt(1 - x * x)) / (np.pi * x * x),
            atol=1e-13,
        )
    for k in (field.RAW, 1):
        np.testing.assert_allclose(field.round_field(0, k), [1, 1])
        np.testing.assert_allclose(field.round_field(5, k), [0, 0])
    with pytest.raises(ValueError):
        field.round_field(1, 1.1)
    with pytest.raises(ValueError):
        field.cosines((0, 0))
    with pytest.raises(ValueError):
        field.system(0)
    # First moments as fractions of the outer response cancel the price.
    a, b = field.profile(False), field.profile(True)
    for s in (2, 3, 4):
        assert a[s][0] / a[1][0] == pytest.approx(b[s][0] / b[1][0], abs=2e-14)


def test_exit_geometry_and_orientation_controls():
    g = field.gram()
    p = field.P
    at = field.distances()
    y = field.hit(False)
    a = p.index((0, 2))
    assert at[0, 2] == 2
    # A scalar radial law about the midpoint predicts zero here.
    t = np.flatnonzero((at[0] == 1) & (at[2] == 1)).item()
    c = field.cosines((0, 2))
    orthogonal = (g[t] - c[t] * c) / sqrt(1 - c[t] ** 2)
    assert 0.0067 < abs(y[a] @ orthogonal) < 0.0069
    # A centrally launched scalar has no preferred axis.
    j = np.flatnonzero(at[0] == 5).item()
    central = y[p.index((0, j))]
    assert abs(central @ field.second(g[0])) > 0.011
    with pytest.raises(ValueError):
        field.cosines((0, j))


@pytest.mark.parametrize("name", flight.LAWS)
def test_deeper_booking_through_reunion(tmp_path, name):
    (tmp_path / name).mkdir()
    task = (name, "belts", 3, 261230008)
    case = json.loads(flight.encode(trial.release((tmp_path, task))))
    report = json.loads(flight.encode(read.extract((tmp_path, case))))
    p = {name: face_trial.schedule(name)[0]}
    n, m = replay.check(tmp_path, p, (case, report))
    assert n >= 3 and m == case["contacts"]
    assert field.distances()[tuple(report[1])] == 3
    bad = deepcopy(case)
    bad["booked"][0][2] ^= 1
    with pytest.raises(AssertionError):
        replay.check(tmp_path, p, (bad, report))
    bad = deepcopy(report)
    bad[2] = (bad[2] + 1) % 20
    with pytest.raises(AssertionError):
        replay.check(tmp_path, p, (case, bad))
    rows = echo.packet(tmp_path, case)
    # No scheduler, private rays, address index, ticks, or nonclosing payments.
    final = [(a[0], a[3], a[6], a[7]) for a in reversed(rows) if 8 in a[7]]
    assert read.receiver(final) == report[2]
    with pytest.raises(ValueError):
        read.receiver(final * 2)
    with pytest.raises(ValueError):
        read.receiver([])


def test_risk_controls():
    # A constant aligned sample obeys the ball inequality, at equality.
    assert score.ball_test(np.ones((100, 2))) < 1e-12
    # A mixture of opposite directions violates it.
    assert score.ball_test(np.tile([[1.0, 1.0], [-1.0, 1.0]], (100, 1))) > log(40)
    tied = score.contrast(np.ones(240), np.ones(120), 2)
    assert tied["diff"] > 0 and tied["log_e"] < 0
    separated = score.contrast(np.ones(240), np.zeros(120), 2)
    assert separated["diff"] < 0 and separated["log_e"] > log(60)
    with pytest.raises(AssertionError):
        score.contrast(np.ones(4), np.zeros(3), 2)


@pytest.mark.parametrize("shared", [False, True])
def test_same_point_and_all_radial_clock_statistics_but_different_receiver(shared):
    a, b = (0, 8), (2, 7)
    graph = field.distances()
    assert graph[a] == graph[b] == 3
    assert (graph[np.ix_(a, b)] == 2).all()
    assert np.array_equal(
        field.gram()[list(a)].sum(axis=0).round(12),
        field.gram()[list(b)].sum(axis=0).round(12),
    )
    # Number of moves changing contact distance by -1, 0, +1
    # per holder. At distance one the downward move closes.
    counts = [(1, 0, 2), (1, 1, 1), (1, 1, 1), (2, 0, 1), (3, 0, 0)]
    for i, j in field.P:
        for u, v in ((i, j), (j, i)):
            s = graph[u, v]
            row = graph[v, graph[u] == 1] - s
            assert tuple(np.bincount(row + 1, minlength=3)) == counts[s - 1]
    lo = bounds.lower_hits(shared)
    i, j = map(field.P.index, (a, b))
    assert lo[i, 9] - (lo[j, 9] + bounds.SCALE - lo[j].sum()) > bounds.SCALE // 500
    # The complete address is weak evidence for these two histories.
    # Lower affinity bound with downward rounded square roots.
    from math import isqrt

    overlap = sum(isqrt(int(v) * int(w)) for v, w in zip(lo[i], lo[j], strict=True))
    assert overlap * 10000 > bounds.SCALE * 9999
    assert 1 - (0.9999) ** (2 * 1536) < 0.52**2
