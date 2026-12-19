"""Check both local counts, the full sign paths and the two scale comparisons."""
import json
from collections import defaultdict

import numpy as np
import pytest

from ...chime import sphere
from ...unison_loom import reader
from .. import clock, clock_trial as trial, law
from . import intervals, predict, replay, station


@pytest.fixture(scope='module')
def archive():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    return trial.read(law.HERE, key, entry)


def test_two_transfers_and_local_intervals(archive):
    info, tape, h = archive
    m = reader.layout(info)
    k = min(len(h), 48)
    count = station.counts(m, k)
    ancestry = np.eye(m.n, dtype=bool)
    for row in count:
        np.testing.assert_array_equal(row, ancestry.sum(axis=1))
        ancestry |= ancestry[info['neighbors']].any(axis=1)
    words = sphere._codes(info).reshape(m.n, -1, 3)[:, :k].astype(int)
    start, end = words//27, words//3 % 3
    moved = (start != end) & ((start+words//9 % 3) % 2 == 1)
    keep = defaultdict(list)
    for i, t, a in zip(*np.where(moved & (start != 1)), strict=True):
        j = info['partners'][i][a]
        if moved[i, t].sum() != 1 or moved[j, t].sum() != 1:
            continue
        if end[j, t, -1] == start[i, t, a]:
            keep[i, j, start[i, t, a]-1].append(t+1)

    n = min(len(h), clock.STOP)
    mask = h[:n] != 0
    d = clock.design(info, tape['lo'][:n]-tape['hi'][:n], mask.astype(int))
    home, tags = trial.routes(info, m, d, mask)
    take = d['write'] <= k
    pairs, candidates = station.repeats(d[take], home[take], tags[take], count)
    assert candidates == sum(len(v) > 1 for v in keep.values())
    assert len({a for p in pairs for a in (p.source, p.target)}) == 2*len(pairs) > 0
    for p in pairs:
        times = keep[p.source, p.target, p.charge]
        assert (p.start, p.end) == (min(times), max(times))
        for a in (p.source, p.target):
            assert count[p.end-1, a] >= 2*count[p.start-1, a]
            use = station.indices(d, home, a, p.start, p.end)
            resets = np.flatnonzero(mask[p.start:p.end, a])+p.start+1
            np.testing.assert_array_equal(d['write'][use], resets)
            assert d['age'][use].sum() == p.length
    with pytest.raises(ValueError):
        station.indices(d, home, pairs[0].source, 0, 0)


def test_two_replays_and_rate_branch(archive):
    info, tape, h = archive
    n = min(len(h), 48)
    scale = np.full((n, h.shape[1]), .825)
    a = np.array([[.2, 1.77], [0., .52]])
    p = replay.direct(info, tape, a, scale=scale, all_signs=True)
    q = replay.direct(info, tape, a*.825, all_signs=True)
    np.testing.assert_allclose(p, q, atol=1.e-12, rtol=0.)
    assert len(p) == np.count_nonzero(h[:n])
    assert intervals.rate_ratio([[-1, 1], [.25, 1]], [[.2, 1], [1, 2]]) == [None, [1., 8.]]


def test_spectral_cover_includes_the_reference(archive):
    info, tape, h = archive
    n = min(len(h), clock.STOP)
    d = clock.design(info, tape['lo'][:n]-tape['hi'][:n], h[:n])
    d = d[d['age'] <= 2]
    angles = np.array([-.31, 1.29])
    row = intervals.spectral_cover(d, d['plus'], angles, 128)
    a, b = np.array(row['cover']).T
    assert np.all(a <= angles) and np.all(angles <= b)
    # Check every independently evaluated point that passes the likelihood test.
    ref = predict.predict(d, angles)
    for x in np.linspace(-.6, .6, 51):
        point = angles+np.array([x, -.5*x])
        alt = predict.predict(d, point)
        lr = np.where(d['plus'], np.log(ref/alt), np.log((1-ref)/(1-alt)))
        if lr.sum() <= np.log(1000):
            assert np.all(a <= point) and np.all(point <= b)


def test_noise_ratio_has_no_absolute_scale():
    rng = np.random.default_rng(576)
    n = 12000
    t = np.tile([0, 0, 1, 1], n//4)
    h = np.tile([0, 1], n//2)
    weight = .1+.9*t
    rows = np.column_stack([h, t, rng.normal(size=n), weight])
    unscaled = intervals.noise_comparison(rows)
    assert unscaled['log_against_growth'] > 100.
    rows[:, 2] *= 12.
    assert intervals.noise_comparison(rows)['log_against_growth'] == pytest.approx(
        unscaled['log_against_growth'])
    rows[:, 2] *= np.sqrt(weight)
    shifted = intervals.noise_comparison(rows)
    assert shifted['log_against_growth'] < -100.
    a, b = shifted['second_over_first']['interval']
    assert 1. < a < 10. < b


def test_power_cover_has_a_separate_scale_per_pair():
    rng = np.random.default_rng(108)
    m = 8000
    ratio = rng.uniform(2, 20, m)
    early, late = rng.normal(size=(2, m))
    late *= ratio**(1/6)
    rows = np.zeros((m, 2, 4))
    rows[:, 1, 1] = 1.
    rows[:, :, 2] = np.column_stack([early, late])
    rows[:, :, 3] = np.column_stack([ratio**(-1/3), np.ones(m)])
    result = intervals.paired_slopes(rows)
    a, b = result['powers']
    assert 0. < b and a < 1/3 < b
    assert result['log_against_growth'] < -100.
    # A Cauchy ratio supplies a separate density calculation.
    y = late/early
    scale = ratio**(1/6)
    expected = np.log((scale+y*y/scale)/(1+y*y)).sum()
    assert result['log_against_growth'] == pytest.approx(expected)
    rows[:, :, 2] *= np.exp(rng.uniform(-6., 6., (m, 1)))
    assert intervals.paired_slopes(rows)['powers'] == pytest.approx(result['powers'])
    rows[:, :, 3] = 1.
    assert intervals.paired_slopes(rows)['powers'] == [None, None]
    with pytest.raises(ValueError):
        intervals.paired_slopes(rows[:, ::-1])


def test_repeated_timing_receipt():
    record = json.loads((predict.HERE/'intervals.json').read_bytes())
    assert sum(record['pairs'].values()) == record['totals']['pairs'] == 1258
    assert record['totals']['labels'] == 23638
    assert record['paired']['n'] == 36764
    lo, hi = record['paired']['powers']
    assert -.058 < lo < 0 < hi < .031
    for role in ('source', 'target'):
        for arm in intervals.fresh.ARMS:
            assert record[role][arm]['log_against_growth'] > np.log(1000)
    for key in ('target_over_source', 'second_over_first'):
        a, b = record['noise'][key]['interval']
        assert a < 1 < b
    assert all(a < 1 < b for a, b in record['ratios']['spindle'])
