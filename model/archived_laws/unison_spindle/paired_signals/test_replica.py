"""Audit the local timing statistic independently of the pooled response."""
import json

import numpy as np
import pytest

from . import read, replica, standalone


def test_independent_delay_and_unknown_origin():
    # A direct sum over all pairs of reports agrees with the determinant.
    rng = np.random.default_rng(358601)
    y = rng.normal(size=(2, 48))
    t = np.arange(48)+1
    weights = y[0, :, None]*y[1, None, :]
    direct = (weights*(t[None, :]-t[:, None])).sum()
    assert abs(direct) > 1
    for origin in (0, 100):
        rows = np.stack((y.sum(axis=1), y@(t+origin)), axis=1)
        assert replica.orientation(rows) == pytest.approx(direct)
        assert replica.orientation(rows[::-1]) == pytest.approx(-direct)
        # Reversing both traces around the midpoint changes only the sign.
        reversed_rows = np.stack((y.sum(axis=1), y[:, ::-1]@(t+origin)), axis=1)
        assert replica.orientation(reversed_rows) == pytest.approx(-direct)
    assert replica.matched([rows, rows[::-1], [[0, 0], [1, 2]]]) == {
        'total':3, 'positive':1, 'tail':.875}


def test_incomplete_replication(tmp_path):
    (tmp_path/'manifest.json').write_text('{}')
    with pytest.raises(ValueError, match='preparation'):
        replica.manifest(tmp_path)


def test_native_moments_and_windows():
    result = json.loads((read.HERE/'native.json').read_bytes())
    assert result['spindle'] != result['loom']
    assert list(result['cases']) == replica.KEYS
    kept = [v for v in result['cases'].values() if isinstance(v, dict)]
    assert len(kept) == result['count']
    for i, epoch in enumerate(('first', 'repeat')):
        moments = np.array([v['launches'][i]['moments'] for v in kept])
        signed = np.linalg.det(moments)
        assert np.min(np.abs(signed)) > 1.e-6
        assert int((signed > 0).sum()) == result['paired'][i]['positive']
        assert result['paired'][i] == replica.matched(moments.tolist())
        for j, band in enumerate(('near', 'far')):
            g = result['groups'][epoch+'_'+band]
            trace = np.asarray(g['trace'])
            assert len(trace) == 48
            assert np.sum(moments[:, j, 0] > 0) == g['hits']
            np.testing.assert_allclose(moments[:, j].sum(axis=0),
                                       [trace.sum(), trace@np.arange(1, 49)])
    assert read.change(result['groups'].values()) == result['change']


def test_standalone_records_check_the_same_sample():
    actual = json.loads((read.HERE/'standalone.json').read_bytes())
    windows = json.loads((read.HERE/'native.json').read_bytes())
    selected = {k:v for k, v in windows['cases'].items() if isinstance(v, dict)}
    assert actual['kernel'] == standalone.KERNEL
    assert set(actual['cases']) == set(selected)
    for key, case in selected.items():
        replay = actual['cases'][key]
        assert replay['through'] == case['launches'][1]['label']+48
        assert 0 <= replay['prefix_max'] <= replay['history_max']
    assert actual['cases']['L2-315093']['prefix_max'] > 2.9
    for key, group in actual['groups'].items():
        ref = windows['groups'][key]
        assert group['loops'] == ref['loops']
        assert group['hits'] == ref['hits'] == len(selected)
        assert group['extra']['hits'] == ref['extra']['hits'] == len(selected)
        assert abs(group['side_z']) < read.Z
    assert actual['paired'] == windows['paired']
    assert read.change(actual['groups'].values()) == actual['change']
    for study in (actual, windows):
        assert all(v['tail'] > .001 for v in study['paired'])
        assert study['change'][0] < 0 < study['change'][1]
