"""Verify the station attribution and numerical rate cover on a previous booking."""

import json

import numpy as np
import pytest

from ...unison_loom import reader
from .. import clock, clock_trial as trial
from . import hands, meters, shape, signs


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    key = 'L2-7093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(base, key, entry)
    chart = meters.Chart.from_report(info)
    pair = shape.shells(chart, signs.Design.from_chart(chart, 2))
    stations = hands.stations(info, pair)
    data = hands.reset_intervals(info, tape, h != 0, stations)
    return info, tape, h, stations, data


def test_reset_windows_against_full_reader(archive):
    info, tape, h, stations, data = archive
    assert [len(stations[k]) for k in ('inner', 'outer')] == [144, 70]
    assert not set(stations['inner']) & set(stations['outer'])
    d = clock.design(info, (tape['lo']-tape['hi'])[:clock.STOP], h[:clock.STOP])
    origin, _ = trial.routes(info, reader.layout(info), d, h[:clock.STOP] != 0)
    for name in stations:
        group = data[name]
        old = d[(d['write'] <= 11) & (d['write'] > d['age']) & np.isin(origin, stations[name])]
        np.testing.assert_array_equal(group['poly'], old['poly'])
        np.testing.assert_array_equal(group['high'], old['high'])
        assert not group['plus'].any()
        np.testing.assert_array_equal(hands.answers(group, h), old['plus'])
        with pytest.raises(ValueError):
            hands.answers(group, h*0)


@pytest.mark.parametrize('arm', ['spindle', 'loom'])
def test_tangent_bound_and_interval_inversion(archive, arm):
    _, _, h, _, sample = archive
    data = sample['inner'].copy()
    data['plus'] = hands.answers(data, h)
    angles = np.array(hands.ANGLES[arm])
    fit = hands.Likelihood(data, data['plus'], arm, angles)
    assert fit.reference == pytest.approx(clock.score(data, *angles))
    for centre in (.1, .6, 1., 1.97):
        p, dp = fit.at(centre)
        np.testing.assert_allclose(p, clock.chance(data, *(angles*centre)), atol=1.e-13)
        delta = 1.e-6
        diff = (fit.at(centre+delta)[0]-fit.at(centre-delta)[0])/(2*delta)
        np.testing.assert_allclose(dp, diff, rtol=1.e-5, atol=1.e-9)
        top = fit.upper(centre, .015)
        for value in np.linspace(centre-.015, centre+.015, 17):
            assert clock.score(data, *(angles*value)) <= top
    cover = fit.cover()
    for r in np.linspace(0, 2, 257):
        if not any(a <= r <= b for a, b in cover):
            assert fit.reference-clock.score(data, *(angles*r)) > hands.LIMIT
    assert any(a <= 1 <= b for a, b in cover)
