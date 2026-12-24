"""Audit event selection, finite decision risks and the received answers."""
import json

import numpy as np
import pytest
from scipy.special import ndtr

from ...unison_loom import reader
from .. import clock_trial, law
from ..registration import prefix
from . import channel, clock_readings, experiment, repeat, results, reversal


def test_disclosed_controls_reproduce_the_unchanged_word():
    key = 'L2-7093'
    meta = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = clock_trial.read(law.HERE, key, meta)
    layout, contrast, pair, ledger = experiment.disclose(info, tape)
    assert set(layout) == {'level', 'faces', 'neighbors', 'partners', 'ballots'}
    actual = experiment.word_at(tape, pair)
    gains = experiment.branch(ledger, pair, actual)
    np.testing.assert_array_equal(gains, experiment.drive.current(info, reader.layout(layout))[:len(gains)])
    loops, electric = experiment.alternate(layout, contrast, gains)
    other = reader.replay(info, tape, h, stop=len(gains))
    np.testing.assert_allclose(loops, other['loop'], atol=1.e-10)
    np.testing.assert_allclose(electric, other['electric'], atol=1.e-10)
    u, t, e = pair
    assert 0 < t < u and len(gains) == u+49
    for bit, when in enumerate((t, u)):
        word = actual.copy()
        word[bit] = 1-word[bit]
        delta = experiment.branch(ledger, pair, word)-gains
        np.testing.assert_array_equal(np.argwhere(delta), [[when, e], [when+1, e]])
        assert delta.sum() == 0
    for _, (_, contacts) in experiment.groups(layout, e):
        assert not contacts[e]


def test_coincident_rivals_and_impossible_deadlines():
    means = np.zeros((4, 48, 1, 1))
    means[2:] = np.sqrt(3.)
    d, loss = channel.distances(means, means[3])
    lo, hi = channel.pair_bounds(d, 0)
    np.testing.assert_allclose(lo, ndtr(-np.sqrt(np.arange(1, 49))/2))
    np.testing.assert_array_equal(lo, hi)
    result = channel.time(d, loss, 0)
    assert result['times']['0.01'][:3] == [22, 22, 1]
    assert channel.time(d, loss, 1)['times']['0.1'] == [49, None, None, None]
    dc, lc = channel.distances(means, means[0], centred=True)
    assert channel.time(dc, lc, 0)['times']['0.01'][1] is None
    with pytest.raises(ValueError):
        channel.time(d, loss[:-1], 0)
    with pytest.raises(ValueError):
        channel.time(d, loss, 2)


def test_separated_and_crossing_segments():
    # Two equal parallel segments, then the same four words labelled across diagonals.
    near = np.array([[-4., -1.], [-4., 1.], [4., -1.], [4., 1.]])
    crossing = np.array([[-4., -4.], [4., 4.], [4., -4.], [-4., 4.]])
    for xy in [near, crossing]:
        means = xy[:, None, None, :]*np.sqrt(3.)
        for k, meter in enumerate(means):
            d, loss = channel.distances(means, meter)
            result = channel.time(d, loss, 0)
            assert result['times']['0.01'][:3] == [1, 1, k//2]
            assert result['times']['0.01'][3] == ('line' if xy is near else 'word')


def test_direct_geometry_and_offset_match_every_prefix():
    rng = np.random.default_rng(1284)
    means = rng.normal(size=(4, 14, 3, 5))
    obs = rng.normal(size=means.shape[1:])
    for centred in [True, False]:
        d, loss = channel.distances(means, obs, centred=centred)
        for bit in (0, 1):
            risks, weights, mids = channel.linear(d, bit)
            y = prefix.WORDS[:, bit]
            for t in range(1, 15):
                p = np.concatenate((means, obs[None]))[:, :t]/np.sqrt(3.)
                if centred:
                    p -= p.mean(axis=1, keepdims=True)
                p = p.reshape(5, -1)
                np.testing.assert_allclose(np.sum((p[:4]-p[4])**2, axis=1), loss[t-1], atol=1.e-11)
                if risks[t-1] >= .5:
                    continue
                q = p[:4]
                w = weights[t-1]@q
                proj = q@w
                left, right = proj[y == 0].max(), proj[y == 1].min()
                assert risks[t-1] == pytest.approx(ndtr((left-right)/(2*np.linalg.norm(w))))
                assert (p[4]@w > (left+right)/2) == (-.5*loss[t-1]@weights[t-1] > mids[t-1])


def test_receipt_retains_every_start_and_the_incorrect_answer():
    record = json.loads((results.HERE/'timing.json').read_bytes())
    wrong = []
    for group, n, kept in [('archive', 72, 8), ('fresh', 48, 3)]:
        row = record[group]
        cases = row['cases']
        assert len(cases) == kept and len(row['omitted']) == n-kept
        assert row == results.receipt(cases, row['omitted'])
        assert not row['residual_failure']
        for k, case in cases.items():
            for name in results.NAMES:
                for risk in channel.RISKS:
                    panel = results.table(case, name, risk=risk)
                    for a, b in panel['gaps']:
                        assert 0 < a == b
                    if risk == .01 and panel['wrong']:
                        wrong.append((k, name, panel['wrong']))
                for band in case['bands'].values():
                    for bit, r in enumerate(band[name]):
                        assert r['end'] == case['word'][bit]
                        assert r['known'] == r['alternate']
                        assert all(a == b for a, b, _ in r['offset'])
    assert wrong == [('L2-535093', 'joint', [['near', 1]])]
    assert results.change([2, None], [3, 4]) == [None, 2]
    assert results.change([1, 2], [4, None]) == [2, None]


def test_endpoint_clock_alternatives_stay_visible():
    record = json.loads((results.HERE/'clocks.json').read_bytes())
    for name in results.NAMES:
        for sample in record.values():
            row = sample[name]
            for tag in ('near', 'far', 'source'):
                assert any(a < np.pi/6 < b for a, b in row['hands'][tag]['angle'])
            r = row['ratio']
            assert r['hand'][0] < 1 < r['hand'][1]
            for mode in ('individual', 'accumulated'):
                assert r[mode]['per_label'][0] < 1 < r[mode]['per_label'][1]
        assert record['together'][name]['ratio']['individual']['interval'][1] < 1.
    broken = dict(labels=[1, 33], bands={'near':{'loops':[{'known':[[1, 2]]}]}})
    with pytest.raises(ValueError):
        clock_readings.intervals(broken, 'loops')


def test_one_correct_message_two_opposite_intervals():
    # Check the independent certificate at a binary threshold with repeated rivals.
    means = np.zeros((4, 8, 1))
    means[2:] = 2*np.sqrt(3.)
    hi, lo, decision = reversal.check(means, means[3], 0, 6)
    assert hi == pytest.approx(ndtr(-np.sqrt(6.)))
    assert lo == pytest.approx(ndtr(-np.sqrt(5.)))
    assert hi < .01 < lo and decision == 1
    with pytest.raises(ValueError):
        reversal.check(means, means[3], 0, 9)
    row = json.loads((results.HERE/'timing.json').read_bytes())['archive']['cases'][reversal.KEY]
    assert row['word'] == [1, 1] and row['labels'] == [36, 86] and row['edge'] == 449
    for risk, expected in [(.01, [50, 49]), (.1, [49, 50])]:
        r = results.table(row, 'joint', risk=risk)
        assert not r['wrong']
        assert [50+b[0]-a[0] for a, b in r['bounds'].values()] == expected


def test_repeat_keeps_every_booking_and_roundoff_changes_the_hand_bound():
    r = json.loads((results.HERE/'repeat.json').read_bytes())
    selected = json.loads((repeat.read.HERE/'standalone.json').read_bytes())['cases']
    keys = set(selected) | {f'L2-{s}' for s in range(426093, 522093, 1000)}
    assert not (r['cases'].keys() & r['omitted'].keys())
    assert r['cases'].keys() | r['omitted'].keys() == keys
    assert r['counts'] == {'included':27, 'short follow-up':2, 'no pair':81}
    assert len(r['cases']) == 27 and not r['residual_failure'] and r['tests'] == 324
    failures = []
    for name in results.NAMES:
        ratios = []
        for key, row in r['cases'].items():
            trial = row['timing'][name]
            for a, b in trial['gaps']:
                assert 0 < a == b
            if trial['wrong']:
                failures.append((key, name, trial['wrong']))
            periods = {}
            for tag, ((a, b), (c, d)) in trial['bounds'].items():
                assert a == b and c == d
                periods[tag] = row['labels'][1]+c-row['labels'][0]-a
            ratios.append(periods['far']/periods['near'])
        measured = r['clocks'][name]['ratio']
        assert measured['label_ratio'] == pytest.approx(np.exp(np.log(ratios).mean()))
        assert measured['individual']['interval'][1] < 1.
        assert measured['accumulated']['interval'][0] < 1 < measured['accumulated']['interval'][1]
        assert measured['individual']['per_label'][0] < 1 < measured['individual']['per_label'][1]
    assert failures == [('L2-401093', 'joint', [['far', 1]])]
    assert list(r['alternate']) == ['L2-315093']
    delta = r['alternate']['L2-315093']['joint']
    assert delta['bounds']['far'][1] == [37, 37]
    assert r['cases']['L2-315093']['timing']['joint']['bounds']['far'][1] == [36, 36]
    other = r['alternate_ratios']['joint']
    assert r['clocks']['joint']['ratio']['hand'][1] < 1 < other['hand'][1]
    assert other['individual']['interval'][1] < 1
    with pytest.raises(ValueError):
        repeat.compact(dict(cases={}), {}, {'unexpected':None})
