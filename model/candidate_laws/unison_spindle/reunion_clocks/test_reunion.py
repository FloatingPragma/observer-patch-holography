"""Audit returning charges, both matched clocks and their transfer controls."""
import json
from pathlib import Path

import numpy as np
import pytest

from ...unison_loom import reader
from .. import charge_survey, charged_flight, clock, clock_trial, overlap_clock, trial_booking
from ..registration import replay, station, terminal
from . import audit, electric, hands, journeys, report


@pytest.fixture(scope='module')
def archive():
    return charged_flight.delivery('L2-7093')


def test_return_uses_the_opening_hand_including_quiet_periods(archive):
    info, tape, h = archive
    mask = h != 0
    trips, roles, owner, counts = journeys.select(info, mask)
    assert counts == dict(first_returns=97, late=15, tied=29, conflict=0, retained=53)
    assert len(trips) == 53
    d = clock.design(info, (tape['lo']-tape['hi'])[:clock.STOP], h[:clock.STOP])
    origin, _ = clock_trial.routes(info, reader.layout(info), d, mask[:clock.STOP])
    keep = d['write'] <= terminal.WIDTH
    d, origin = d[keep], origin[keep]
    np.testing.assert_array_equal(roles, owner[d['write']-1, origin])
    assert np.any(roles != owner[d['write']-1, d['receiver']])
    for q, start, end, home, away in trips:
        home_reads = station.indices(d, origin, home, start, end)
        assert np.all(roles[home_reads] == q)
        assert len(away) == end-start
        assert np.all(owner[np.arange(start, end), away] == 2*q)
    for i, size in enumerate((65, 116), 1):
        assert np.count_nonzero(abs(roles) == i) == size
        assert d['age'][abs(roles) == i].sum() == 138
    bad = mask.copy()
    bad[0, 88] = False
    with pytest.raises(ValueError, match='missing sign'):
        journeys.select(info, bad)


def test_meter_contrasts_and_shared_edges(archive):
    info, tape, h = archive
    trips, _, owner, _ = journeys.select(info, h != 0)
    m, v, j, edges = electric.fuse(info, tape, h != 0, len(owner))
    estimates = electric.estimate(trips, m, v, j, edges)
    panels = electric.panels(trips, j, edges)
    w = (abs(owner) == 1).astype(int)-(abs(owner) == 2)
    assert estimates['count'][0] == 138
    for lag in (0, 1):
        i = electric.PANELS.index((lag, 'all', 0))
        np.testing.assert_array_equal(panels[i], np.roll(w, -lag, axis=0))
        np.testing.assert_array_equal(panels[i], panels[i+1]+panels[i+2])
        quiet = panels[i+3] != 0
        assert not j[:, edges][quiet].any()
        assert not estimates['transfer'][:, i+3].any()
        for k, kind in enumerate(electric.KINDS):
            for r, source in ((k, m), (k+3, m-j)):
                ref = charge_survey.contrast(source, v, edges, panels[i], kind)
                assert estimates['total'][r, i] == pytest.approx(ref['total'])
                assert estimates['copies'][i] == ref['multiplicity']
                assert estimates['gradient'][r, i] == pytest.approx(ref['gradient'])
    zero = electric.estimate([], m, v, j, edges)
    assert all(not x.any() for x in zero.values())
    assert electric.summary([zero])['current_all_0']['endpoint']['radius'] == 0


def test_separate_propagator_at_all_contacts(archive, monkeypatch):
    info, tape, h = archive
    _, _, _, edges = electric.fuse(info, tape, h != 0, terminal.WIDTH)
    scale = hands.scales(info, tape, h != 0, edges)
    xy = np.array([clock.LOW, clock.LOW*clock.RHO])
    angles = np.tile(xy, (scale.shape[2], 1))
    direct = replay.direct(info, tape, angles, scale=scale, all_signs=True)
    # Normalize both replays on the same prefix.
    monkeypatch.setattr(overlap_clock, 'STOP', terminal.WIDTH)
    contrast = (tape['lo']-tape['hi'])[:terminal.WIDTH]
    mask, _, p = overlap_clock.predicted(info, contrast)
    np.testing.assert_array_equal(mask, h[:terminal.WIDTH] != 0)
    for i, label in enumerate(('fixed', 'endpoint', 'integrated', 'unit_endpoint', 'unit_integrated')):
        np.testing.assert_allclose(direct[:, i], p[label], rtol=0., atol=1.e-7)
    np.testing.assert_array_equal(scale[0, :, 5:7], 1.)
    np.testing.assert_array_equal(scale[1:, :, 5:7], scale[:-1, :, 1:3])
    np.testing.assert_allclose(scale[:, :, [3, 4, 7, 8]].mean(axis=(0, 1)), 1.)
    with pytest.raises(ValueError, match='incomplete local clock'):
        replay.direct(info, tape, angles, scale=scale[:-1])


def test_withhold_every_sign_and_check_the_power_bound(archive):
    info, tape, h = archive
    settings = report.settings()
    assert abs(settings[1, 0]) < .001
    _, roles, owner, _ = journeys.select(info, h != 0)
    _, _, _, edges = electric.fuse(info, tape, h != 0, len(owner))
    a = hands.compare(info, tape, h, -h, settings, roles, owner, edges)
    b = hands.compare(info, tape, -h, h, settings, roles, owner, edges)
    np.testing.assert_array_equal(a['data'], b['data'])
    np.testing.assert_array_equal(a['bits'], ~b['bits'])
    np.testing.assert_array_equal(a['moments'], b['moments'])
    assert not np.array_equal(a['scores'], b['scores'])
    assert a['error'] < 1.e-7
    with pytest.raises(ValueError, match='different detector'):
        hands.compare(info, tape, h, np.zeros_like(h), settings, roles, owner, edges)
    with pytest.raises(AssertionError):
        hands.compare(info, tape, h, -h, settings, -roles, owner, edges)


def test_all_outcomes_of_a_small_experiment():
    p = np.array([.01, .5, .76])
    q = np.array([.71, .4, .52])
    bits = np.indices((2,)*len(p)).reshape(len(p), -1)
    x, y = [np.prod(np.where(bits, v[:, None], 1-v[:, None]), axis=0) for v in (p, q)]
    moments = audit.moments(p, q)
    np.testing.assert_allclose(moments, np.log((x/y)**audit.ORDERS[:, None] @ y))
    np.testing.assert_allclose(moments[audit.ORDERS == 2],
                               np.log1p((p-q)**2/(q*(1-q))).sum())
    # Most powerful decision at size .01, randomizing at the boundary.
    order = np.argsort(-x/y)
    remaining = .01-np.r_[0., y[order].cumsum()[:-1]]
    best = x[order]@np.clip(remaining/y[order], 0., 1.)
    assert 0 < best <= audit.ceiling(moments, size=.01) < 1.
    with pytest.raises(ValueError, match='interior'):
        audit.moments(p, np.zeros_like(q))


def test_archived_inference_and_controls():
    result = json.loads(Path(__file__).with_name('report.json').read_bytes())
    assert result['source'] == trial_booking.digest(report.SOURCE)
    counts = result['counts']
    assert counts['first_returns'] == sum(counts[k] for k in ('late', 'tied', 'conflict', 'retained'))
    assert counts['retained'] == 11822
    meter = result['meters']
    assert meter['current_quiet_0'] == meter['previous_quiet_0']
    for when in ('current', 'previous'):
        full = meter[when+'_all_0']
        for key in ('curvature', 'endpoint', 'integrated'):
            for q in (0, -1, 1):
                r = meter[when+'_all_'+str(q)][key]
                assert r['total'] > r['radius']
                assert abs(r['transfer']-r['total']) < r['radius']
            assert abs(full['loop_'+key]['total']) < full['loop_'+key]['radius']
            quiet = meter[when+'_quiet_0'][key]
            assert abs(quiet['total']) < quiet['radius']
        assert full['reports'] == 26672
        assert abs(full['cross']['total']) < full['cross']['radius']
    observed = result['hands']
    assert observed['n'] == [476784, 13774, 23739]
    assert observed['max_error'] < 1.e-7
    assert observed['cutoff'] == pytest.approx(hands.LIMIT)
    for law in ('spindle', 'loom'):
        row = observed[law]
        for group in ('home', 'traveller'):
            assert row[group]['reports'] == full['reports']
            assert max(row[group]['against'].values()) < hands.LIMIT
        assert all(lo < 1 < hi for r in row['traveller_over_home'] if r for lo, hi in [r])
    assert observed['loom']['traveller_over_home'][0] is None
    sp = observed['spindle']
    assert min(sp['other']['against'].values()) > hands.LIMIT
    assert sp['matched_ceiling']['previous_unit_integrated'] < .0356
    assert sp['matched_ceiling']['current_integrated'] < .161
    assert 4 == sum(x > hands.LIMIT for x in observed['loom']['other']['against'].values())
