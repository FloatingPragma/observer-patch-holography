"""Recompute the reported intervals from the archived sufficient statistics."""
import json
from pathlib import Path

import numpy as np
import pytest

from .. import trial_booking
from ..paired_signals import standalone
from ..registration import local_turn
from . import audit, direct, fresh, gain, report, waiting

HERE = Path(__file__).parent


def read(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


@pytest.mark.parametrize('name', ['archive', 'repeat'])
def test_all_field_intervals(name):
    result = read(name)
    assert result['kernel'] == standalone.KERNEL
    assert result['histories'] == len(fresh.KEYS) == len(local_turn.KEYS) == 288
    counts, force = result['counts'], result['force']
    assert 6*counts['turns'] == (3*counts['last']+2*counts['shared']+
                                 counts['transfer']+counts['kept'])
    n = {k:v['n'] for k, v in force.items()}
    assert n['home']+n['traveller'] == counts['kept']
    assert n['traveller'] == n['quiet']+n['crossing'] == n['vacancy']+n['double']
    for group in gain.GROUPS:
        row = force[group]
        a, b = np.array(row['score']), np.array(row['variance'])
        assert row['stop_z'] == pytest.approx(a[0]/np.sqrt(b[0]))
        assert direct.invert(a, b) == row['rate']
        assert row['stop_z'] > direct.Z
        assert any(lo <= 1 and (hi is None or hi >= 1) for lo, hi in row['rate'])
    for guide in gain.GUIDES:
        readings = result['guided'][guide]
        for group, row in readings['gains'].items():
            assert row['n'] == n[group]
        for i, j in gain.PAIRS:
            row = readings['matched'][i+'_over_'+j]
            x, y = row['products']
            a, b, c = row['gradient']
            assert a*c >= b*b
            s, t = row['hessian']
            cuts = [(x, y, a/(2*p), b/(2*p), c/(2*p), gain.TAIL*(s+p), gain.TAIL*(t+p))
                    for p in gain.PRICES]
            assert gain.possible(cuts) == row['ratio']


def test_separate_deliveries_and_matching():
    old, new = read('archive'), read('repeat')
    assert set(local_turn.KEYS).isdisjoint(fresh.KEYS)
    assert old['manifests'] == json.loads(report.SOURCE.read_bytes())['manifests']
    assert old['counts']['returns'] == read('report')['counts']['retained']
    assert len(set(old['manifests'].values()) | set(new['manifests'].values())) == 4
    assert new['calibration'] == trial_booking.digest(local_turn.LEARNED)
    assert 'hand' not in old
    hand = new['hand']
    assert hand['error'] < 1.e-7
    assert hand['cutoff'] == pytest.approx(waiting.LIMIT)
    assert hand['paired'][1] == new['force']['quiet']['n']
    assert hand['held']['joint']['n'] <= hand['paired'][0] <= hand['quiet']
    assert hand['all']['joint']['n']+hand['quiet'] == new['counts']['turns']
    for sample in (hand['held'], hand['all']):
        assert sample['joint']['n'] == sample['vacancy']['n']+sample['double']['n']
        for control in ('moves', 'wait'):
            assert sample['joint'][control]['groups'] == sum(
                sample[group][control]['groups'] for group in ('vacancy', 'double'))

    assert new['counts']['returns'] == 11991
    assert hand['paired'] == [2993, 7337]
    assert hand['held']['joint']['n'] == 2646
    for sample in (hand['held'], hand['all']):
        for group in waiting.NAMES:
            for test in ('fixed', 'moves', 'wait'):
                item = sample[group][test]
                assert item['loom'] < waiting.LIMIT
                reject = group == 'joint' or test != 'wait'
                assert (item['spindle'] > waiting.LIMIT) == reject
    individual = hand['individual']
    assert individual['matched'] == 2557
    ceiling = audit.ceiling(np.array(individual['log_moments']))
    assert individual['power_at_one_per_thousand'] == pytest.approx(ceiling)
    assert ceiling < .01425
    active, control = [hand['turns'][k] for k in ('spindle', 'loom')]
    for arm in (active, control):
        assert arm['terminal_overlap']
        assert arm['held'] == 2345
        assert arm['immediate']['n']+hand['held']['joint']['n'] == hand['all']['joint']['n']
    assert active['quiet'][1][0] > .47
    assert active['quiet_over_moving'][1][0] < 1 < active['quiet_over_moving'][1][1]
    assert control['quiet'][1][0] < 0
    assert control['quiet_over_moving'] == [None, None]
