"""Audit hidden assignments, local stencil, sensor independence and timing sets."""
import json

import numpy as np
import pytest

from ...chime import ports
from ...unison_loom import connection, reader
from .. import clock_trial as trial, law, trial_booking as booking
from . import choice, read


@pytest.fixture(scope='module')
def archive():
    base = law.HERE
    key = 'L2-7093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    return trial.read(base, key, entry)


def test_disjoint_repeated_meters_and_blinding(archive):
    info, tape, h = archive
    bits = tape['lo'] > tape['hi']
    pair = choice.choose(info, bits)
    assert pair == (33, 1, 381)
    u, t, e = pair
    ledger = choice.disclosed(info, bits, pair)
    initial = tape['lo'][0]-tape['hi'][0]
    rows = list(choice.axes(info, initial, pair, ledger, bits[t, e]))
    # The first axis cannot use even the first setting.
    first = next(choice.axes(info, initial, pair, ledger, not bits[t, e]))
    np.testing.assert_array_equal(rows[0][2], first[2])
    np.testing.assert_array_equal(rows[0][3], first[3])
    for name in ('near', 'far'):
        np.testing.assert_array_equal(rows[0][1][name], rows[1][1][name])
    bands = first[1]
    assert not (bands['near'] & bands['far']).any()
    assert t+choice.LENGTH <= u
    # Compare one arm to the independently implemented prefix and suffix loops.
    layout = reader.layout(info)
    starts = reader.pulses(ports.H[layout.port], initial/np.sqrt(12))
    out = choice.forecasts(connection.Mesh(info), starts, ledger, e, t)
    actual = out[1-int(bits[t, e])]
    expected = reader.replay(info, tape, h, stop=t+choice.LENGTH+1)['loop']
    np.testing.assert_allclose(actual, expected[t+1:], rtol=0., atol=1.e-7)
    incident = np.zeros(layout.corners, dtype=bool)
    for corners, ids, _ in layout.rings:
        incident[corners] = (ids == e).any(axis=1)
    assert incident.sum() == 2
    assert (out[0][0, incident] != out[1][0, incident]).any()
    np.testing.assert_allclose(out[0][0, ~incident], out[1][0, ~incident], atol=1.e-11)


def test_meters_are_the_actual_data(archive):
    info, tape, _ = archive
    _, answer = choice.measure(info, tape)
    _, negative = choice.measure(info, dict(tape, rate=-tape['rate']))
    assert answer[:2] == negative[:2]
    for a, b in zip(answer[2], negative[2], strict=True):
        assert a['sign'] == b['sign']
        for name in ('near', 'far'):
            np.testing.assert_array_equal(a[name][1], -b[name][1])
            assert a[name][1].any()


def test_centroid_keeps_weak_and_disconnected_cases():
    lags = read.LAGS
    assert read.fieller(np.zeros(len(lags)), 3.) == [[None, None]]
    for trace in (lags*2., lags-16.5, lags/100., np.ones(len(lags))*10):
        intervals = read.fieller(trace, 3.)
        for t in np.linspace(-60, 60, 241):
            diff = lags-t
            inside = any((lo is None or t >= lo) and (hi is None or t <= hi)
                         for lo, hi in intervals)
            assert inside == (abs(diff@trace) <= read.Z*np.sqrt(3*(diff@diff)))
    assert len(read.fieller(lags-16.5, 3.)) == 2
    groups = [dict(centroid=[[x-1, x+1]]) for x in (4, 9, 6, 14)]
    assert read.change(groups) == [-1, 7]
    groups[0]['centroid'] = [[None, None]]
    assert read.change(groups) == [None, None]


def test_extended_hides_the_tested_setting_when_windows_overlap(archive):
    info, tape, _ = archive
    bits = tape['lo'] > tape['hi']
    pair = choice.choose(info, bits)
    ledger = choice.disclosed(info, bits, pair)
    contrast = tape['lo'][0]-tape['hi'][0]
    def orientation(i, j):
        return [v[2] for v in choice.axes(info, contrast, pair, ledger, i, second=j)]
    first, repeat = orientation(0, 0)
    np.testing.assert_array_equal(first, orientation(1, 0)[0])
    np.testing.assert_array_equal(repeat, orientation(0, 1)[1])
    assert first.shape[0] == repeat.shape[0] == choice.LONG
    assert pair[0]-pair[1] < choice.LONG


def test_inclusion_and_hidden_bit_scores():
    short, long = [json.loads((read.HERE/name).read_bytes())
                   for name in ('pairs.json', 'extended.json')]
    pins = [booking.digest(p) for p in read.PINS]
    assert short['manifests'] == long['manifests'] == pins
    runs = {k:v for pin in read.PINS for k, v in json.loads(pin.read_bytes()).items()}
    assert set(short['cases']) == set(long['cases']) == set(runs)
    for key, case in short['cases'].items():
        extra = long['cases'][key]
        if not isinstance(case, dict):
            assert case == extra
            continue
        a, b = case['launches']
        assert b['label']-a['label'] >= choice.LENGTH
        assert b['label']+choice.LENGTH <= min(choice.STOP, runs[key]['writes'])
        if b['label']+choice.LONG > runs[key]['writes']:
            assert extra == 'short follow-up'
        else:
            assert case['edge'] == extra['edge'] and case['homes'] == extra['homes']
            for x, y in zip(case['launches'], extra['launches'], strict=True):
                assert (x['label'], x['sign']) == (y['label'], y['sign'])
    for panel in (short, long):
        cases = [v for v in panel['cases'].values() if isinstance(v, dict)]
        assert len(cases) == panel['count']
        for i, epoch in enumerate(('first', 'repeat')):
            for j, band in enumerate(('near', 'far')):
                group = panel['groups'][epoch+'_'+band]
                sums = [r['launches'][i]['sums'][j] for r in cases]
                assert group['hits'] == sum(x > 0 for x in sums)
                assert sum(group['trace']) == pytest.approx(sum(sums))
                trace = np.array(group['trace'])
                # The last bit of a finite endpoint can depend on the dot product implementation.
                intervals = read.fieller(trace, 3*group['loops'])
                for actual, saved in zip(intervals, group['centroid'], strict=True):
                    assert actual == pytest.approx(saved, rel=0, abs=1.e-12)
                assert abs(group['side_z']) < read.Z
        assert read.change(panel['groups'].values()) == panel['change']
