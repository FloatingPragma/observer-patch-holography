"""Optical checks by invariant distances and independent contact and link updates."""
import json
from math import acosh, cosh, log, sqrt

import numpy as np
import pytest

from ..unison import candidate
from ..unison_loom import balance, connection
from . import aperture, bearings, remote, shell, spacing, survey
from .clock import HERE


def saved(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


CASES = saved('shell')


def check_time(xyz, cells, record, aperture_result, scale):
    k = shell.KAPPA
    homes = record['homes']
    u = xyz[homes]
    v = np.array(record['centre'])
    assert abs(sum(record['weights'])-1) < 1.e-9 and min(record['weights']) > -1.e-9
    assert np.linalg.norm(v-np.array(record['weights']) @ xyz[record['support']]) < 1.e-9
    far = np.linalg.norm(u-v, axis=1).max()
    assert abs(far*scale-record['flat']) < 1.e-9
    assert abs(far**2+v@v-1) < 1.e-8
    # From the invariant between static points in areal coordinates, R=1.
    r = k*scale/sqrt(1+(k*scale)**2)
    def travel(a, w):
        z = (1-r*r*(a@w))/(sqrt(1-r*r)*sqrt(1-r*r*(w@w)))
        return acosh(float(max(z)))/k
    assert abs(travel(u, v)-record['bulk']) < 1.e-9
    assert abs(travel(u, v/np.linalg.norm(v))-record['surface']) < 1.e-9
    tile = cells[homes]
    if aperture_result['verdict'] == 'moved':
        v = np.array(aperture_result['centre'])
    where = aperture.detector(tile, v/np.linalg.norm(v))
    bary = np.linalg.solve(tile.transpose(0, 2, 1), where[:, :, None])
    assert np.all(bary > -1.e-8) and np.max(abs(np.linalg.norm(where, axis=1)-1)) < 1.e-8
    got = travel(where, v)
    assert abs(got-aperture_result.get('alternative', aperture_result['time'])) < 1.e-9
    assert (got < 1) == (aperture_result['verdict'] in ('fits', 'moved'))
    if aperture_result['verdict'] == 'too_far':
        a, b = cells[aperture_result['pair']]
        if 'normal' in aperture_result:
            n = np.array(aperture_result['normal'])
            assert abs(np.linalg.norm(n)-1) < 1.e-9 and (a@n).min() > 0 and (b@n).max() < 0
            chord = (a@n).min()-(b@n).max()
        else:
            x, y = a.sum(0), b.sum(0)
            x, y = x/np.linalg.norm(x), y/np.linalg.norm(y)
            angle = np.arccos(x@y)-np.arccos(min(a@x))-np.arccos(min(b@y))
            assert angle > 0
            chord = 2*np.sin(angle/2)
        assert chord*scale > 2*np.sinh(k)/k


@pytest.mark.parametrize('key', CASES)
def test_static_ball(key):
    info, tape, signs, _ = spacing.receive(HERE/'records'/key)
    tiles = spacing.geometry.chart(info['faces']).xyz[np.asarray(info['faces'])]
    xyz = tiles.sum(1)
    xyz /= np.linalg.norm(xyz, axis=1)[:, None]
    study = CASES[key]
    wide = saved('aperture')[key]
    scale = study['radius_in_local_periods']
    current = shell.chart(key)['summary']
    for label, expected in study['summary'].items():
        measured = current[label]
        assert measured['total'] == expected['total']
        assert measured['minimum_kappa'] == pytest.approx(expected['minimum_kappa'], abs=1.e-7)
        for name in ('bulk', 'flat', 'surface'):
            assert measured[name]['fit'] == expected[name]['fit']
            assert measured[name]['worst'] == pytest.approx(expected[name]['worst'], abs=1.e-7)
    assert set(study['sources']) == {str(q['edge']) for q in study['tests']}
    # Verify forward reachability with the original order, separate from the
    # backward pass that sets locations before the current settings.
    _, pairs, ids, _, _ = candidate.appointments(info)
    for e, val in study['sources'].items():
        j = list(ids).index(int(e))
        reached = set(pairs[j])
        for pair in pairs[j+1:]:
            if reached.intersection(pair):
                reached.update(pair)
        assert sorted(reached) == val['homes']
    got = aperture.report(key, study)
    for label in ('pair', 'affected', 'fixed'):
        for status in ('fits', 'moved', 'open', 'too_far'):
            assert got[label][status] == wide[label][status]
        for item, value in zip(study['tests'], wide[label]['records'], strict=True):
            support = study['sources'][str(item['edge'])] if label == 'fixed' else item[label]
            check_time(xyz, tiles, support, value, scale)
    b = bearings.check(key)
    assert abs(b['edge_range'][1]-b['edge_range'][0]) < 2.e-8
    for typ in ('edge_clock', 'pair_clock'):
        for field, value in b[typ].items():
            assert abs(value-saved('bearings')[key][typ][field]) < 1.e-6
        assert b[typ]['with_centre'] < log(20)
    # Recentring at both receivers preserves every off-diagonal light delay.
    axes, _ = bearings.axes(info)
    for who in (0, 319):
        k = b['edge_clock']['kappa']
        t, x = bearings.recenter(axes, scale, k, who)
        assert abs(t[who]-1) < 1.e-9
        assert np.max(abs(np.outer(t, t)-x@x.T-1-(k*scale)**2*(1-axes@axes.T))) < 1.e-7
        i, j = spacing.reader.layout(info).pair.T
        assert abs(cosh(k)-max(t[i]*t[j]-(x[i]*x[j]).sum(1))) < 1.e-7


def test_central_clock():
    results = survey.report()
    for key, v in results.items():
        saved_v = saved('survey')[key]
        assert v['turns'] == saved_v['turns']
        assert all(t['return_write'] == t['launch']+2 for t in v['turns'])
        assert np.allclose(v['losses'], saved_v['losses'], atol=1.e-6, rtol=0.)
        assert 2.44 < v['minimum_centre_roundtrip'] < 2.48
        assert v['second_loop_loss'] < 1 and v['later_loop_loss'] > 700
        info, tape, signs, _ = spacing.receive(HERE/'records'/key)
        flux = balance.observations(info, tape, signs)[2]
        alt = connection.Mesh(info)
        _, _, u, _, _, _ = spacing.settings(key)
        def loss(b):
            links, e = u.copy(), np.zeros_like(u)
            score = []
            for j in range(24):
                loops, force = alt.evaluate(links)
                score.append(((connection.channels(loops)-tape['rate'][j])**2).sum()/6)
                e += flux[j, :, None, None]*connection.Y-b*force
                links = links @ connection.drift(e)
            return np.array(score)
        assert np.max(abs(loss(3*v['required_for_hops'])-loss(1/3)-v['losses'])) < 1.e-6


def test_remote():
    r = remote.result()
    assert r['observed'] == [[40, 40, 28], [10, 10, 12]]
    assert r['reversed'] == [[40, 40, 40], [10, 10, 0]]
    assert float(r['bound']['delay_lower'].split()[0][1:]) > 1.0003
    key = r['key']
    info, tape, _, _ = spacing.receive(HERE/'records'/key)
    visits, pairs, order, _, _ = candidate.appointments(info)
    layers = spacing.sphere._layers(pairs, visits)
    k = r['write']-1
    start = spacing.sphere._codes(info).reshape(320, -1, 3)[:, k-1, 2].astype(int)//3 % 3
    for bit, name in enumerate(('observed', 'reversed')):
        compare = tape['lo'][k] > tape['hi'][k]
        compare[r['edge']] = bit
        answers = spacing.sphere._pass(start.copy(), layers, compare[order].astype(int))
        assert answers[r['homes']].tolist() == r[name]
    tiles = spacing.geometry.chart(info['faces']).xyz[np.asarray(info['faces'])[r['homes']]]
    axis = tiles[0, 2]-tiles[1, 1]
    proj = tiles @ (axis/np.linalg.norm(axis))
    assert min(proj[0]) > .50143 and max(proj[1]) < -.50320
    data = saved('aperture')[key]['affected']['records']
    assert [row['pair'] for row in data if row['verdict'] == 'too_far'] == [r['homes']]
