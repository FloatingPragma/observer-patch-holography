"""Audit the two-choice selection, time cuts, projections and four-way bound."""

from dataclasses import replace
from itertools import product
import json

import numpy as np
import pytest

from .. import clock_trial as trial, law
from . import panel, relay, relay_signals as signals, routes


@pytest.fixture(scope='module')
def archive():
    base = law.HERE
    key = 'L2-7093'
    info, tape, h = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    return info, tape, h, *relay.select(info, tape)


def test_separate_bookings():
    first = sum(panel.GROUPS.values(), [])
    second = sum(panel.RELAYS.values(), [])
    assert len(set(first+second)) == 1536
    assert (second[0], second[-1]) == ('L2-4194093', 'L2-4961093')


def test_return_truth_table_and_reselection(archive):
    info, tape, _, z, settings, labels = archive
    assert z.markers() == ((259, 2, 13), (127, 3, 4))
    assert z.unit == -1 and z.local == 9
    assert labels == (1, 1)
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    for (x, y), (v, f) in settings.items():
        assert z.assignment(f) == (x, y)
        assert relay.choose(info, c, v, f) == z
        again = relay.table(c, v, f, z)
        for k in settings:
            np.testing.assert_array_equal(again[k][0], settings[k][0])
        assert v[z.B, z.receive, 2]//3 % 3 == 1-x
        assert v[z.A, z.back, 2]//3 % 3 == 1-x*y
    for fake in (replace(z, local=z.local+1), replace(z, unit=1)):
        with pytest.raises(ValueError):
            relay.table(c, words, flips, fake)


def test_forecast_does_not_read_assignments_or_later_gains(archive):
    info, tape, _, z, settings, _ = archive
    opening = tape['lo'][0]-tape['hi'][0]
    for prefix in (True, False):
        count = z.release+1 if prefix else info['passes']
        cut = {k:(v[:,:count], None) for k,(v, _) in settings.items()}
        expected, edges = signals.forecasts(info, opening, z, settings, prefix=prefix)
        reduced, _ = signals.forecasts(info, opening, z, cut, prefix=prefix)
        np.testing.assert_array_equal(reduced, expected)
        check, _ = signals.forecasts(info, opening, z, cut, direct=True, prefix=prefix)
        np.testing.assert_allclose(check, expected, rtol=0., atol=1.e-7)
        assert len(edges) == 3
        assert np.linalg.norm(expected[1]-expected[2]) > 0.


def test_cut_before_first_different_word(archive):
    info, tape, _, z, settings, labels = archive
    result = signals.read(info, z, tape, settings, labels)
    changed = {k:v.copy() for k,v in tape.items()}
    for k in ('rate', 'lo', 'hi', 'close'):
        changed[k][z.local:] += 1.e3
    again = signals.read(info, z, changed, settings, labels)
    for k in signals.INSTRUMENTS:
        assert result[k+'_before'] == again[k+'_before']
        assert result[k+'_full'] != again[k+'_full']
        assert result[k+'_early'] == again[k+'_early']


def test_unknown_offset_and_late_scale():
    delta = np.arange(30, dtype=float).reshape(10, 3)**2
    scale = np.sqrt(delta+1.)
    for k in signals.LAGS:
        r = signals.residual(delta, scale, k)
        assert np.linalg.norm(r) > 1.e-6
        np.testing.assert_allclose((r/scale).sum(axis=0), 0., atol=1.e-12)
        late = np.zeros_like(delta)
        late[k:] = delta[:-k]
        assert abs(signals.dot(r, late/scale)) < 1.e-10
        assert abs(signals.dot(r, delta/scale-r)) < 1.e-10
    assert signals.residual(delta[:0], scale[:0], 1).size == 0


def test_arbitrary_additive_means_and_capping():
    table = np.array([3., 7., -4.]).reshape(3, 1, 1)
    scale = np.ones((1, 1))
    for base, first, second in product((-1.e3, -1., 0., .1, 1., 1.e3), repeat=3):
        scores = []
        for x, y in relay.CASES:
            value = (base+x*first+y*second)*scale
            scores.append(signals.scores(table, value, scale, x, y))
        assert abs(sum(r['mixed'] for r in scores)) < 1.e-9
        assert sum(r['mixed'] > 0 for r in scores) <= 3
        assert sum(np.exp(signals.capped([r])['log_e']) for r in scores) <= 4+1.e-12
    for x, y in relay.CASES:
        actual = table[x*(1+y)]
        s = signals.scores(table, actual, scale, x, y)
        assert s['mixed'] == s['power']/2
        assert s['signal'] == x*s['power']


def test_force_gain_matches_local_field_equations(archive):
    from ...chime import ports
    from ...unison_loom import connection, reader
    from ..paired_signals import choice
    from . import relay_force

    info, tape, _, z, settings, labels = archive
    actual = settings[labels][0]
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    phase = (tape['lo'][0]-tape['hi'][0])*np.sqrt(connection.S)/2
    link = reader.pulses(ports.H[grid.port], phase)
    electric = np.zeros_like(link)
    # Calculate noiseless expectations only for a unit test of the map.
    answers = {k:[] for k in ('rate', 'lo', 'hi', 'close')}
    for flux in choice.gains(grid, actual)[:z.back+1]:
        faces, grad = mesh.evaluate(link)
        answers['rate'].append(connection.channels(faces))
        for k in ('lo', 'hi'):
            answers[k].append(connection.central(electric))
        link, electric = mesh.step(link, electric, flux, grad)
        answers['close'].append(connection.central(electric))
    products = relay_force.sample(info, {k:np.stack(v) for k,v in answers.items()}, z, actual)
    for k in ('A0', 'B0', 'before0'):
        col, order = products[k]
        s, ww, uw, uu = col.T
        np.testing.assert_allclose(uw, s*ww, atol=1.e-12)
        np.testing.assert_allclose(uu, s*s*ww, atol=1.e-12)
        assert abs(order[0]) < 1.e-12
        assert any(lo <= 1 <= hi for lo,hi in relay_force.cover(col))
    assert abs(products['A1'][1][0]) > 1.e-4


def test_time_order_is_invariant_and_bounds_the_null_variance():
    from .relay_force import cover, skew
    rng = np.random.default_rng(413)
    u, w = rng.normal(size=(2, 12, 3))
    stat = (u*skew(w)).sum()
    assert np.isclose(stat, -(w*skew(u)).sum())
    assert np.isclose(stat, ((u+1)*skew(w-7)).sum())
    upper = np.sum(skew(u)**2+skew(w)**2)
    for g in (0., .3, -8., 1.e5):
        d = np.array([-.62, .77, 1.53])*g
        r = (u-d*w)/np.sqrt(1+d*d)
        x = (w+d*u)/np.sqrt(1+d*d)
        assert np.isclose((r*skew(x)).sum(), stat)
        assert np.sum(skew(x)**2) <= upper
    s = np.tile([.1, .2, .3], (12, 1))
    u = 1.4*s*w
    row = np.stack((s, w*w, u*w, u*u), axis=-1).reshape(-1, 4)
    intervals = cover(np.tile(row, (1000, 1)))
    assert len(intervals) == 1
    a, b = intervals[0]
    assert 1.2 < a < 1.4 < b < 1.6
