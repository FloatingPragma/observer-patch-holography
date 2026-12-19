"""Check both new samples, the Loom control and a whole independent replica."""
from collections import Counter
import json
from pathlib import Path

import numpy as np
import pytest

from ...unison import observer
from ...unison_loom import law as loom
from .. import trial_booking as booking
from . import angles, apparatus, predict, read, revisit, routes

HERE = Path(__file__).parent
LOOM = loom.HERE/'return_clock'


def sample(folder, prefix=''):
    manifest = folder/f'{prefix}manifest.json'
    result = json.loads((folder/f'{prefix}signs.json').read_bytes())
    assert result['manifest'] == booking.digest(manifest)
    return json.loads(manifest.read_bytes()), result


def test_the_same_comparisons():
    a, first = sample(HERE)
    b, second = sample(LOOM)
    assert a.keys() == b.keys()
    for key in a:
        x, y = a[key], b[key]
        for col in ('home.json', 'pass.npz'):
            assert x['files'][col] == y['files'][col]
        assert x['files']['versions.npz'] != y['files']['versions.npz']
        assert first['receipts'][key] == second['receipts'][key]
    assert first['moving']['high'][0][0] > second['moving']['high'][-1][-1]
    _, repeat = sample(HERE, 'repeat_')
    assert first['terminal']['positive']['upper_tail'] < .01
    assert repeat['terminal']['positive']['upper_tail'] > .01
    assert repeat['moving']['low'][0][0] > 0
    assert repeat['moving']['high'][0][0] > repeat['moving']['low'][-1][-1]


@pytest.mark.parametrize('folder,prefix', [(HERE, ''), (LOOM, ''), (HERE, 'repeat_')])
def test_sample(folder, prefix):
    manifest, result = sample(folder, prefix)
    seeds = apparatus.REPEAT if prefix else apparatus.FRESH
    assert set(seeds).isdisjoint(apparatus.PILOT)
    assert list(manifest) == list(result['receipts']) == [f'L2-{s}' for s in seeds]
    assert max(r['writes'] for r in manifest.values()) > routes.PREFIX
    assert min(r['writes'] for r in manifest.values()) < routes.PREFIX
    for row in manifest.values():
        assert row['source'] == ('loom' if folder == LOOM else 'spindle')
        assert row['collider'] == booking.KERNEL
        assert row['strength'] == apparatus.STRENGTH
        assert [x['receiver'] for x in row['receipts']] == [0, 319]
        assert len({x['active_sha256'] for x in row['receipts']}) == 1
        assert all(x['last_repair'] == row['writes'] < x['seal'] for x in row['receipts'])
    total = sum(map(Counter, result['receipts'].values()), Counter())
    assert total['tied'] and total['initial'] and total['no_intermediate']
    assert total['admitted'] == result['terminal']['all']['signs']
    assert total['returned'] == result['terminal']['return']['signs']
    assert total['owners'] == result['calibrated']['local']['signs']
    assert result['operator_error'] < 1.e-9
    for condition in result['terminal'].values():
        assert set(condition['log_tests']) == set(predict.CONTROLS)
        assert min(condition['log_tests'].values()) > -np.log(angles.RISK)
    assert not result['moving']['touches_equal']
    local, = result['calibrated']['local']['intervals']
    moving, = result['calibrated']['moving']['intervals']
    assert moving[0] < local[0] < local[1] < moving[1]


def test_one_complete_preparation():
    """Replay the first service booking. BLAS-dependent array bytes may differ."""
    seed = apparatus.FRESH[0]
    key = f'L2-{seed}'
    native, tape, book = loom.simulate(2, seed, exchange=apparatus.SpindleTraveller,
                                      hand_stream=638)
    info, fields, h, receipts = observer.delivered(
        native, tape, book, 0, corner_bundle=True)
    manifest, result = sample(HERE)
    assert receipts['receiver'] == 0
    assert info['passes'] == manifest[key]['writes']
    counts, tests, _ = read.compare(routes.plan(info, fields), h, True)
    expected = result['receipts'][key].copy()
    expected.pop('owners')
    assert counts == expected
    assert len(tests) == counts['admitted']


def test_count_tail():
    p = np.array([.3, .7, .97])
    a, b, c = p+predict.MARGIN
    assert read.upper_tail(p, 2) == pytest.approx(a*b+a*c+b*c-2*a*b*c)


def test_fewer_same_path_echoes():
    exact = []
    for prefix in ('', 'repeat_'):
        data = json.loads((HERE/f'{prefix}revisit.json').read_bytes())
        manifest, signs = sample(HERE, prefix)
        assert data['manifest'] == signs['manifest']
        for row in data['returns']:
            assert row['booking'] in manifest
            a, b = row['spans'][0], row['spans'][-1]
            assert a[1] <= b[0]
            if a[2] == b[2]:
                assert a[1]-a[0] == b[1]-b[0]
                exact.append(a[2])
            else:
                assert row['booking'] == 'L2-151093'
                assert (a[2], b[2]) == ([196, 184, 196], [196, 276, 120, 256, 184, 196])
    assert len(exact) == 5


def test_trace_through_multiple_contacts():
    seed = 151093
    log, tape, book = loom.simulate(2, seed, exchange=apparatus.SpindleTraveller,
                                   hand_stream=638)
    info, fields, _, _ = observer.delivered(log, tape, book, 319, corner_bundle=True)
    seen = revisit.groups(info, routes.plan(info, fields))
    k = (196, 196, 1, (184, 196))
    assert seen['detectors'][k] == [(27, 30, (196, 184, 196)),
                                   (30, 32, (196, 276, 120, 256, 184, 196))]
    assert len([route for route in seen['crossings'] if route[:4] == k]) == 2
