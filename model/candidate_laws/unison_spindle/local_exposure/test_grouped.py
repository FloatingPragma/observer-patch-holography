"""Independently check the orientation, grouping and variance bound."""

from hashlib import sha256
import json
from math import sqrt

import numpy as np
import pytest

from . import grouped, panel, ratio


def test_separate_prespecified_settings():
    panel.verify_plan(repeat=True)
    assert len(set(panel.REPEATS)) == 96
    assert set(panel.KEYS).isdisjoint(panel.REPEATS)
    assert panel.REPEATS[0] == 'L2-18500093' and panel.REPEATS[-1] == 'L2-18595093'
    assert sha256((panel.HERE/'REPEATS.md').read_bytes()).hexdigest() == panel.REPEAT_PLAN


def test_leg_directions_can_differ():
    a = np.zeros((1, 1, 2, 3, 3))
    a[0, 0, :, 0] = [[0, 3, 4], [-1, 0, 0]]
    a[0, 0, :, 1] = [[10, 5, 0], [1, 4, 9]]
    a[0, 0, :, 2] = [[5, 0, 5], [-2, 8, 3]]
    k = np.diag([8., 4., 1.])[None, None]
    x, y, v = grouped.project(a, k, 'own', False)
    np.testing.assert_allclose(x.ravel(), [3., -1.])
    np.testing.assert_allclose(y.ravel(), [4., 2.])
    np.testing.assert_allclose(v.ravel(), [52/25, 8.])
    a[..., 0, :] = 0.
    np.testing.assert_array_equal(grouped.project(a, k, 'own', False)[0].ravel(), [10., 1.])
    with pytest.raises(ValueError):
        grouped.project(a, k*0, 'own', True)


def test_one_scale_for_both_sums():
    x = np.arange(12.).reshape(3, 2, 2)
    y = -2*x
    v = np.ones_like(x)
    v[0, 0] = [9., 2.]
    v[1, 0] = [1., 5.]
    a, b = grouped.pool(x, y, v, 'home')
    np.testing.assert_allclose(a, np.array([[12, 15], [18, 21]])/sqrt(18))
    # Sum before taking the maximum. The two totals at home 0 are 11 and 8.
    np.testing.assert_allclose(b[0], np.array([-24., -30.])/sqrt(11))
    np.testing.assert_allclose(b[1], np.array([-36., -42.])/sqrt(3))
    for mode, count in zip(grouped.GROUPS, (2, 3, 6, 1), strict=True):
        assert grouped.pool(x, y, v, mode)[0].shape == (count, 2)
    with pytest.raises(ValueError):
        grouped.pool(x, y, v, 'missing')


@pytest.mark.parametrize('swap', [True, False])
@pytest.mark.parametrize('axis', ratio.AXES)
def test_individual_groups_recover_the_first_reader(axis, swap):
    rng = np.random.default_rng(42)
    raw = rng.normal(size=(11, 5, 2, 3, 3))
    noise = np.tile(np.diag([.8, 2., 3.]), (11, 5, 1, 1))
    outputs = grouped.pool(*grouped.project(raw, noise, axis, swap), 'pair')
    reference = ratio.project(raw.reshape(-1, 2, 3, 3), noise.reshape(-1, 3, 3),
                              [1, 1], swap, axis)
    np.testing.assert_allclose(outputs, reference)


def test_summary_round_trip():
    tree = {'selection': [1, 4], 'a': {'b': {'c': {'d': {'cover': [[0., None]]}}}}}
    assert json.loads(panel.dump(tree)) == tree
    with pytest.raises(ValueError):
        panel.dump({'bad': float('nan')})


@pytest.mark.parametrize('which', ['home', 'preparation'])
def test_unstable_calibration_can_reverse_a_pooled_reading(which):
    # Deterministic stress case for the grouping, separate from the records.
    # The first signal visits sensitive stations, the next visits others.
    # Every station has equal exposure on the two intervals.
    y = np.tile([[5., 0.], [0., 5.]], (64, 12, 1))
    v = np.ones_like(y)
    x = y*np.tile([4., 1.], 12)[None, :, None]
    if which == 'preparation':
        x, y = x.transpose(1, 0, 2), y.transpose(1, 0, 2)
        v = np.ones_like(y)

    def test_gain(group):
        a, b = grouped.pool(x, y, v, group)
        return grouped.blind.Evidence(a, b).read()

    assert test_gain(which)['decision'] == 'unresolved'
    assert test_gain('pair')['decision'] == 'unresolved'
    assert test_gain('all')['decision'] == 'earlier'


def test_repeated_settings_are_distinct():
    first, second = panel.pins(), panel.pins(True)
    assert len(set(second.values())) == 96
    assert set(first.values()).isdisjoint(second.values())


@pytest.mark.parametrize('repeat', [False, True])
def test_evidence_and_unresolved_cases(repeat):
    record = json.loads((panel.HERE/('repeat_results.json' if repeat else 'grouped.json')).read_bytes())
    original = json.loads((panel.HERE/'results.json').read_bytes())
    pins = panel.pins(repeat)
    assert record['plan'] == (panel.REPEAT_PLAN if repeat else panel.PLAN)
    assert record['manifests'] == panel.digest(list(pins.values()))
    assert record['kernel'] == panel.standalone.KERNEL
    assert record['homes'] == original['homes']
    assert record['receivers'] == [0, 319]
    assert len(record['passes']) == len(pins)
    if not repeat:
        assert record['passes'] == original['passes']
    counts = {}
    choices = ('own', 'bisector') if repeat else ('own', 'bisector', 'contact', 'fixed')
    total = 0
    for code, needed in [('4-16', 23), ('2-8', 13)]:
        results = record[code]
        assert results['starts'] == sum(v >= needed for v in record['passes'])
        for index, (order, target) in enumerate([('first', .25), ('last', 4.), ('equal', 1.)]):
            expected = {a+'-'+t for a in choices for t in ('open', 'close')}
            assert set(results[order]) == expected
            for name, entries in results[order].items():
                assert set(entries) == set(grouped.GROUPS)
                axis = name.split('-')[0]
                for group, result in entries.items():
                    total += 1
                    cover = result['cover']
                    assert any(a <= target and (b is None or b >= target) for a, b in cover)
                    dec = result['decision']
                    if dec == 'unresolved':
                        assert result['log_equal'] < ratio.LIMIT
                    else:
                        assert dec == ('later' if index == 0 else 'earlier')
                        assert index != 2 and result['log_equal'] > ratio.LIMIT
                        if index == 0:
                            assert cover[-1][1] < 1
                        else:
                            assert cover[0][0] > 1
                    decisions = counts.setdefault(group, {method: [0, 0] for method in choices})
                    decisions[axis][int(needed == 13)] += int(dec != 'unresolved')
                    if not repeat and group == 'pair' and axis != 'own':
                        previous = original[code]['hidden'][order][name]
                        assert previous['decision'] == dec
                        assert result['log_equal'] == pytest.approx(previous['log_equal'], abs=1.e-8)
    assert total == (96 if repeat else 192)
    if repeat:
        assert counts == {
            'home': {'own': [4, 4], 'bisector': [4, 3]},
            'preparation': {'own': [4, 3], 'bisector': [3, 3]},
            'pair': {'own': [0, 0], 'bisector': [0, 0]},
            'all': {'own': [4, 4], 'bisector': [4, 4]},
        }
    else:
        full = {'own': [4, 4], 'bisector': [4, 4], 'contact': [4, 4], 'fixed': [1, 0]}
        assert counts == {'home': full, 'all': full,
                          'preparation': dict(full, contact=[4, 1]),
                          'pair': {'own': [1, 0], 'bisector': [0, 0],
                                   'contact': [0, 0], 'fixed': [0, 0]}}
