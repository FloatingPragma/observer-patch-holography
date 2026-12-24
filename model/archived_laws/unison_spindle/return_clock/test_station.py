"""Check the local intervals, shared meter removal and scale invariance."""
import json

import numpy as np
import pytest

from ...unison_loom import law as loom
from .. import clock_trial as trial
from . import routes, station


def test_episode_edges():
    root = loom.HERE/'clock_replica'
    key = 'L2-106093'
    info, tape, h = trial.read(root, key, json.loads((root/'manifest.json').read_bytes())[key])
    trips = routes.plan(info, tape)
    rows, mask, _, _ = station.events(info, trips)
    assert rows
    m = routes.reader.layout(info)
    seen = set()
    for r, span, slots in rows:
        assert r.origin == r.steps[-1].home
        assert h[r.start-1, r.origin] and h[r.end-1, r.origin]
        assert set(slots) == set(np.flatnonzero((m.pair == r.origin).any(axis=1)))
        assert (span.start, span.stop) == (r.start-1, r.end-1)
        for t in range(span.start, span.stop):
            for e in slots:
                assert mask[t, e] and (t, e) not in seen
                seen.add((t, e))
    assert len(seen) == mask.sum()


def test_only_common_mode():
    rng = np.random.default_rng(77)
    field = rng.normal(size=(11, 5))
    a, b, c = rng.normal(size=(3, 10, 5))
    tape = dict(lo=np.vstack([field[0], field[1:]+a+b]),
                hi=np.vstack([field[0], field[1:]+a-b]),
                close=field[1:]+c)
    z = station.residuals(tape, 10)
    np.testing.assert_allclose(z, a-c, atol=1.e-14)
    tape['lo'][1:] -= 2*b
    tape['hi'][1:] += 2*b
    np.testing.assert_allclose(station.residuals(tape, 10), z, atol=1.e-14)


def test_radial_ratio():
    rows = np.array([[2., 2., 8.], [2., 4., 1.], [4., 5., 19.]])
    n, m, energy = rows.T
    result = station.compare(rows, 45., 6)
    def density(v):
        return np.prod(v**(-1.5))*(energy@(1/v))**(-1.5*len(n))
    assert result['per_crossing'] == pytest.approx(np.log(density(n)/density(m)))
    rows[:, 2] *= 17
    scaled = station.compare(rows, 45*17, 6)
    for k in ('per_crossing', 'per_trip'):
        assert scaled[k] == pytest.approx(result[k])
    np.testing.assert_allclose(scaled['all']['interval'], result['all']['interval'])


@pytest.mark.parametrize('prefix', ['', 'repeat_'])
def test_same_event_pairs(prefix):
    results = json.loads((station.HERE/f'{prefix}station.json').read_bytes())
    signs = json.loads((station.HERE/f'{prefix}signs.json').read_bytes())
    assert results['manifest'] == signs['manifest']
    assert set(results['selection']) == set(signs['receipts'])
    for key, counts in results['selection'].items():
        assert sum(counts.values()) == signs['receipts'][key].get('returned', 0)
    sample = results['comparisons']
    assert sample['all']['episodes'] == sum(r['used'] for r in results['selection'].values())
    assert sample['all']['episodes'] == results['hand']['signs']
    for name in ('short', 'long', 'all'):
        left, right = sample[name]['interval']
        assert left < 1 < right
    assert sample['per_trip'] > 0 and sample['per_crossing'] > 0
    assert results['hand']['log_tests']['per_crossing'] > 0
