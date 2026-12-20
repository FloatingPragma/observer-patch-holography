"""Adversarial checks on meter calibration, recovered geometry and pulse predictions."""

from itertools import combinations

import numpy as np
import pytest
from scipy.stats import norm

from model.candidate_laws.unison_dwell.read import receive
from model.candidate_laws.unison_loom import balance, reader
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_spindle.surface_recovery import (
    analyse, angles, collect, common, dials, support, surface, withheld,
)


def test_opening_vs_forward_amplitudes():
    for seed in (6093, 7093, 8093, 9093):
        info, tape, signs, _ = receive(clock.HERE/f'records/L2-{seed}')
        data = clock.design(info, (tape['lo']-tape['hi'])[:clock.STOP], signs[:clock.STOP])
        data = data[data['write'] == 1]
        for bank in (0, 1):
            schedule = collect.schedule(bank)
            _, _, contacts, side, homes = schedule
            assignment = balance.design(info)[0].astype(int)[np.ix_(homes, contacts)]*side
            slots, swaps, pulses, answers = collect.opening(info, tape, signs, signs, schedule)
            paths = dials.routes(assignment, slots[None], swaps[None], pulses[None], (answers[0] != 0)[None])
            _, detector, _ = paths
            assert len(detector) == len(data)
            g = dials.regressors(reader.layout(info).port[contacts], paths)
            for a, b in [(0, 0), (.524, 1.37), (-1.12, 2.4)]:
                found = g[np.arange(len(detector)), homes[detector] % 2]@dials.features(a, b)
                actual = abs(clock.amplitude(data, a, b))**2
                expect = np.full(320, np.nan)
                expect[data['receiver']] = actual
                np.testing.assert_allclose(found, expect[homes[detector]], atol=2.e-13, rtol=0.)


def test_project_by_direct_integration():
    info, tape, signs, _ = receive(clock.HERE/'records/L2-6093')
    record = balance.observations(info, tape, signs)
    raw = collect.measurements(info, tape)
    for ours, other in zip(raw, [record[i] for i in (2, 6, 7, 8)], strict=True):
        np.testing.assert_array_equal(ours, other)
    flux, before, after, loop = raw
    for width in collect.WIDTHS:
        x, z = collect.project(*raw, width)
        for k in range(len(x)):
            block = slice(k*width, (k+1)*width)
            boundaries = np.empty((width+1, 480))
            boundaries[0], boundaries[-1] = before[block][0], after[block][-1]
            boundaries[1:-1] = (before[block][1:]+after[block][:-1])/2
            weights = [1+min(j, width-1-j) for j in range(width)]
            expected = weights@(flux[block]-np.diff(boundaries, axis=0))
            np.testing.assert_allclose(x[k], expected, atol=1.e-12, rtol=0.)
            np.testing.assert_allclose(z[k], weights@loop[block], atol=1.e-12, rtol=0.)


def test_support_risk_and_known_signs():
    n = 2*162*480
    risk = (2*n*(5*norm.sf(6)+norm.sf(5.75))
            + 2*5*162*np.exp(-18)+2*480*1.e-6)
    assert risk < .01
    # Exact orthogonal instrument products with the calibrated noise variances.
    vx, vz = support.variances(4)
    gains = np.array([[0., .3], [-.33, 0.], [.31, -.39], [0., 0.]])
    n, strength = 16000, 25.
    g = n*(strength+vz)*np.eye(len(gains))
    x2 = n*(vx+strength*(gains**2).sum(axis=0))
    rows = (g, n*strength*gains, x2, n, 4)
    np.testing.assert_array_equal(support.operator(rows)[0], np.sign(gains))
    np.testing.assert_array_equal(support.certify(rows)[0], np.sign(gains))
    with pytest.raises(ValueError, match='bounded'):
        support.certify((np.eye(4), *rows[1:]))
    with pytest.raises(ValueError, match='rejected'):
        support.certify((g, rows[1], 100*x2, n, 4))


def test_ellipse_contains_possible_coefficients():
    g = np.array([[30., -3.], [-3., 40.]])
    t = np.array([4., 7.])
    q, vx, vz = 5., 1., 2.
    _, _, x, y, b, _, a, c, r = support.ellipses(g, t, 3., q, vx, vz)
    for u, v in ((0., 0.), (.5, -.8), (.2, .4)):
        w = np.array([u, v])
        direct = 3.-2*w@t+w@g@w-q*(vx+vz*w@w)
        expanded = x*(u-a)**2+y*(v-c)**2+2*b*(u-a)*(v-c)-r
        np.testing.assert_allclose(expanded, direct, atol=1.e-12)


def test_sign_consistency_and_whole_map():
    incidence = np.zeros((4, 6), int)
    for k, (a, b) in enumerate(combinations(range(4), 2)):
        incidence[a, k], incidence[b, k] = 1, -1
    shape = surface.Surface(incidence)
    maps, counts = analyse.compare(shape, shape)
    assert len(maps) == 24 and counts['after_two'] == {2: 6}
    assert shape.euler == 2
    assert not np.any(withheld.triangles(shape)@incidence.T)
    incidence[0, 0] *= -1
    with pytest.raises(ValueError, match='inconsistent'):
        surface.Surface(incidence)
    incidence[0, 0] = 0
    with pytest.raises(ValueError, match='incomplete'):
        surface.Surface(incidence)


def test_recover_unlabelled_archived_stations():
    info, _, _, _ = receive(clock.HERE/'records/L2-6093')
    incidence = balance.design(info)[0].astype(int)
    loops = balance.loops(info, incidence).T
    corners, ring, contacts, side, homes = collect.schedule(1)
    graph = surface.Surface(loops[np.ix_(corners, contacts)]*np.outer(ring, side))
    assert graph.euler == 2
    assert len(graph.maps(graph)) == 120
    actual = incidence[np.ix_(homes, contacts)]*side
    w = withheld.triangles(graph)
    where, orientation = withheld.correspondence(w.T, actual.T)
    np.testing.assert_array_equal(w[where]*orientation[:, None], actual)
    charts, keys, settings, which = dials.settings(graph, actual)
    assert (len(charts), len(settings)) == (120, 30)
    match, = np.flatnonzero((keys == homes).all(axis=1))
    np.testing.assert_array_equal(settings[which[match]], reader.layout(info).port[contacts])
    assert np.sum(which == which[match]) == 4
    assert np.sum((which == which[match]) & ((keys-homes) % 2 == 0).all(axis=1)) == 2
    with pytest.raises(ValueError):
        withheld.correspondence(w.T, actual[:-1].T)
    actual[0] = actual[1]
    with pytest.raises(ValueError, match='unresolved'):
        withheld.correspondence(w.T, actual.T)


def test_full_turn_and_tangent_bound():
    a, b = -.6, 1.4
    p = dials.features(a, b)
    np.testing.assert_allclose(dials.features(a+2*np.pi, b-2*np.pi), p, atol=1.e-14)
    d = np.column_stack((np.eye(7), -p))
    q = d.T@d
    value, center, _ = angles.fit(q)
    np.testing.assert_allclose(center, p[1:])
    assert abs(value) < 1.e-12
    box = np.array(angles.cover(q, 1.e-5))
    assert np.all(box[:, 0] <= [a, b]) and np.all(box[:, 1] >= [a, b])
    assert np.max(np.diff(box)) < .01
    with pytest.raises(ValueError, match='unresolved'):
        angles.fit(np.zeros_like(q))


def test_one_home_can_leave_ambiguity():
    maps = np.array([[1, 0, 2], [2, 0, 1]])
    left, right = [b'a', b'b', b'c'], [b'b', b'a', b'c']
    expected = [[True, True, True], [False, True, False]]
    np.testing.assert_array_equal(common.candidates(left, right, maps), expected)
    # A shorter history cannot imitate two reports ending in silence.
    assert common.labels(np.zeros((1, 1), int), 2) != common.labels(np.zeros((1, 2), int), 2)
    np.testing.assert_array_equal(analyse.relative(np.array([[0, 1, 2]]),
                                                   np.argsort(maps)), maps)
