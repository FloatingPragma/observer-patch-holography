"""Check the path selection, enclosure, clock assignments and hidden windings."""

import json
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev as cheb
import pytest

from model.candidate_laws.unison_dwell.read import receive
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_spindle.contact_phase import (
    check, cover, later, meetings, paths, phase, placement, scale, study,
)


@pytest.fixture(scope='module')
def archive():
    info, tape, signs, _ = receive(clock.HERE/'records/L2-6093')
    initial, n = paths.extract(info, tape, signs, signs)
    observations = [(0, initial, n, 0.)]+list(later.trace(info, tape, signs, signs, stop=8))
    return info, tape, signs, observations


def test_pulse_order_and_independent_angles(archive):
    info, tape, _, observations = archive
    # Change both rotations separately, including the two internal gaps.
    rates = np.array([[.26, 1.17], [-.81, .53], [.7, 0.]])
    setting = np.array([[.05, .72, .11], [.41, -.32, 0.],
                        [.33, .39, .75], [.21, .21, .14]])
    elapsed = np.tile(setting, (320, 1, 1))
    direct = check.direct(info, tape, elapsed, rates)
    seen = set()
    for _, data, n, _ in observations:
        compare = next(direct)
        received = np.concatenate([r['home'] for r in data.values()])
        assert len(received) == len(set(received)) <= n
        for tag, rows in data.items():
            if not len(rows):
                continue
            seen.add(tag)
            pulse = paths.gaps(tag)
            c, powers = phase.amplitude(rows, pulse)
            angles = setting[list(pulse)]
            x = np.vstack((angles*rates[:, 0], angles.sum(axis=0)*rates[:, 1]))
            answer = abs(c@np.exp(-1j*powers@x))**2
            np.testing.assert_allclose(answer, compare[rows['home']], atol=1.e-10, rtol=0.)
            if tag in scale.REVERSE:
                continue
            f, v = phase.design(rows, pulse)
            values = np.vstack((np.cos(f@x), np.sin(f@x), np.ones((1, len(rates)))))
            np.testing.assert_allclose(v@values, answer, atol=1.e-12)
    assert seen == set(paths.ROUTES)


def test_tangent_and_reduced_loss(archive):
    initial = archive[3][0][1]
    rng = np.random.default_rng(998)
    for tag in ('13', '12', '23', '22'):
        gaps = paths.gaps(tag)
        for arm, full in enumerate(phase.forms(initial[tag], gaps)):
            simple = scale.reduce_form(full, gaps, arm)
            t = rng.uniform(0., .6, size=4)
            u = t if not arm else np.array([t[0]+t[3], *t[1:3]])
            np.testing.assert_allclose(simple.loss(u), full.loss(scale.profile(arm, gaps, t)))
            lower, actual = cover.margins([simple], u[None], .1, 0.)
            np.testing.assert_allclose(actual[0], simple.loss(u))
            trials = u+rng.uniform(-.1, .1, size=(100, len(u)))
            assert np.all(simple.loss(trials) >= lower[0]-1.e-12)
            cells = cover.cover([full], 3)
            assert np.all(cells[:, 0] <= full.base) and np.all(full.base <= cells[:, 1])
    assert paths.gaps('31') == (0, 1, 2, 1, 2, 3)
    assert study.reverse(initial)[1]['excess']['closing'] == 0.


def test_shared_schedule(archive):
    info, tape, _, observations = archive
    peers = np.array(info['partners'])
    time, record = meetings.solve(peers)
    assert (record['low'], record['high']) == (1, 3)
    walk = record['walk']
    assert walk[0] == walk[-1]
    differences = []
    for a, b in zip(walk, walk[1:]):
        h, = set(a).intersection(b)
        rank = [sorted([h, v]) for v in peers[h]]
        differences.append(rank.index(b)-rank.index(a))
    assert set(differences) == {-1, 1}
    assert differences.count(1) == 3*differences.count(-1)
    rng = np.random.default_rng(53)
    perm = rng.permutation(len(peers))
    relabelled, _ = meetings.solve(perm[peers[np.argsort(perm)]])
    np.testing.assert_array_equal(time, relabelled[perm])
    chart = time/time.max()
    assert check.compare(info, tape, chart, observations)[0] < 1.e-10
    x, y = .37, .52
    nodes = score = 0.
    for _, data, _, _ in observations:
        nodes += placement.score(data, chart)[0]
        score += placement.score(data, chart, [x], [y])[0][0, 0]
    value = cheb.chebval2d(2*x-1, 2*y-1, placement.polynomial(nodes))
    assert abs(value-score) < 1.e-10
    peers[0, 0] = peers[0, 1]
    with pytest.raises(ValueError):
        meetings.solve(peers)


def test_fast_shared_clock(archive):
    info, tape, _, observations = archive
    times, _ = meetings.solve(np.asarray(info['partners']))
    m, n = 1, 3
    for _ in range(5):
        m, n = n, 3*n-m
    rate = np.array([[1., clock.RHO], [0., 1.]])
    first = np.zeros((320, 4, 2))
    first[:, 0] = clock.LOW
    contacts = clock.LOW+2*np.pi*(m//times.max())*times
    big = np.diff(contacts, axis=1, prepend=0., append=clock.LOW+2*np.pi*m)
    assert big[:, 1:3].min() >= 2*np.pi-1.e-10
    units = np.dstack((first, big, big))
    direct = check.direct(info, tape, units, np.tile(rate, (2, 1)))
    for t, _, _, _ in observations:
        forecast = next(direct)
        np.testing.assert_allclose(forecast[:, 1], forecast[:, 3], atol=1.e-10, rtol=0.)
        assert max(abs(forecast[:, 0]-forecast[:, 2])) < 2*np.pi*(t+1)*abs(clock.RHO*m-n)


def test_signed_records():
    root = Path(__file__).parent
    records = json.loads((root/'study.json').read_bytes())
    for key in ('first', 'common', 'relay'):
        batch = records[key]
        assert batch['skipped']+sum(batch['routes'].values()) == batch['signs']
        for arm in ('spindle', 'loom'):
            calibration = batch['slow'][arm]
            for k, (low, high) in calibration['outer'].items():
                a, b = calibration['witnesses'][k]
                assert low-1.e-10 <= a <= b <= high+1.e-10
            x, y = calibration['opening_only']
            assert x < clock.LOW < y
            for profile in (calibration, batch['reverse_check'][arm]):
                diff = profile['excess']
                assert min(diff['stopped'], diff['even']) > cover.ALLOW+.1
                assert (diff['closing'] > cover.ALLOW) == (arm == 'spindle')


def test_fresh_comparison():
    book = json.loads(Path(__file__).with_name('shared.json').read_bytes())
    counts = book['counts']
    assert book['selected'] == sum(counts[k] for k in paths.ROUTES) == 68079
    assert counts['answers'] == counts['skipped']+book['selected']
    assert book['largest_probability_difference'] < 1.e-7
    test = book['spindle']
    assert test['slack'] >= 40*book['selected']*book['largest_link_difference']
    assert test['widest']-test['slack'] > cover.ALLOW
    assert book['direct_check']['witness']+test['slack'] < cover.ALLOW
    assert test['witnesses']['span_max'] >= 11/64
    assert test['witnesses']['span_max'] <= test['outer']['span_max'] < .175
    assert book['loom']['excess'] == 0.
    for k in ('common', 'relay', 'agendas'):
        assert sum(book[k]['spread'].values()) == book[k]['starts']
        for sample in book[k]['examples'].values():
            assert sample['low']*sample['up'] == sample['high']*sample['down']
            assert sample['walk'][0] == sample['walk'][-1]
    events = book['relay']['events']
    assert len(events) == 47 and sum(e['last'] == [2, 2] for e in events) == 8
    assert sum(sum(e['last']) == 5 for e in events) == 35
    assert all(e['sum'] == e['outward']+e['inward'] for e in events)
    assert book['max_return_fraction'] == test['outer']['span_max']*max(
        e['sum']/e['span'] for e in events)
    assert book['max_return_fraction'] < .117
