"""Check electric integration, contact matching and the finite moment bound."""
import json

import numpy as np
import pytest
from scipy.optimize import linprog
from scipy.stats import f

from .. import clock_trial as trial, law
from . import decision_intervals, fresh, period, prefix, repeat


def test_disjoint_contacts_and_placement():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, _ = trial.read(law.HERE, key, entry)
    groups = period.apertures(info, 381)
    assert sum(x.astype(int) for x in groups.values()).max() == 1
    assert np.flatnonzero(groups['source']).tolist() == [381]
    record = dict(launch=[2, 34, 381],
                  decisions={b:dict(calibrated=[[10, 0], [15, 1]]) for b in ('near', 'far')})
    # The electrical integration takes no loop readings and no hand signs.
    fields = {k:tape[k] for k in ('lo', 'hi', 'close')}
    result = period.observe(info, fields, (33, 1, 381), record)
    assert result['source']['labels'] == 32
    assert result['short']['labels'] == 18
    for b in ('near', 'far'):
        residuals = np.array([[(tape['hi'][t, e]+tape['lo'][t, e])/2
                               -tape['close'][t-1, e] for t in range(12, 49)]
                              for e in np.flatnonzero(groups[b])])
        row = result[b]
        assert row['labels'] == 37
        assert row['accumulated'] == pytest.approx((residuals.sum(axis=1)**2).mean())
        assert row['individual'] == pytest.approx((residuals**2).sum(axis=1).mean())
    record['decisions']['near']['calibrated'][1] = None
    with pytest.raises(ValueError):
        period.observe(info, fields, (33, 1, 381), record)


def test_one_ratio_covered_by_direct_f_tails():
    for a, b in [(1, 1), (12, 3), (57, 3002), (2001, 50)]:
        upper = period.error_bound([a], [b])
        lower = -period.error_bound([b], [a])
        assert f.sf(np.exp(upper), a, b) <= .0005
        assert f.cdf(np.exp(lower), a, b) <= .0005
    with pytest.raises(ValueError):
        period.error_bound([2, 1], [1, 0])


def test_reversing_the_two_intervals_inverts_the_ratio():
    rows = {k:{'a':dict(meters=1, labels=k, accumulated=2*k, individual=4*k),
               'b':dict(meters=k, labels=k+1, accumulated=3*k, individual=5*k)}
            for k in range(1, 15)}
    p = period.compare(rows, 'a', 'b')
    q = period.compare(rows, 'b', 'a')
    for key in period.READINGS:
        assert p[key]['raw']*q[key]['raw'] == pytest.approx(1.)
        np.testing.assert_allclose(p[key]['interval'], 1/np.array(q[key]['interval'])[::-1])


def test_electrical_repeat_preserves_opposite_directions():
    directory = law.HERE/'registration'
    base = json.loads((directory/'period.json').read_bytes())
    other = json.loads((directory/'repeat.json').read_bytes())
    assert set(other['cases']).isdisjoint(other['excluded'])
    assert set(other['cases']) | set(other['excluded']) == set(fresh.KEYS)
    assert len(other['cases']) == 6 and len(other['excluded']) == 42
    assert other['counts'] == prefix.summary(other['decisions'])
    assert other['direction'] == repeat.directions(other['cases'])
    assert other['direction']['shorter'] == 2 and other['direction']['longer'] == 4
    assert sum(v['truth'][2] == 1 for v in other['decisions'].values()) == 3
    for arm in [*base.values(), other]:
        r = period.comparisons(arm['cases'])
        assert r['short_over_near']['accumulated']['interval'][1] < .68
        by_label = r['far_over_near']['individual']['per_label']
        assert by_label[0] < 1 < by_label[1]
        a, b = r['far_over_near']['individual']['interval']
        if arm is other:
            assert a < 1 < b
        else:
            assert b < 1
        saved = arm.get('ratios', arm.get('measurements'))
        for key in r:
            for mode in period.READINGS:
                np.testing.assert_allclose(r[key][mode]['interval'], saved[key][mode]['interval'],
                                           rtol=2.e-6)


def test_reader_reversals_and_sensitivity_to_one_history():
    data = decision_intervals.report()
    initial, replay, other = (data[k] for k in ('spindle', 'javascript', 'repeat'))
    for sample, counts, ratio, limits in [
        (initial, (8, 1, 5), .96589410, (.95511244, .97869462)),
        (replay, (8, 0, 6), .96668292, (.95595248, .97955540)),
        (other, (2, 0, 4), 1.02388099, (.98825573, 1.05400009)),
    ]:
        assert (sample['shorter'], sample['equal'], sample['longer']) == counts
        assert sample['far_over_near'] == pytest.approx(ratio)
        omitted = sample['without'].values()
        assert (min(omitted), max(omitted)) == pytest.approx(limits)
    assert {k for k, v in other['without'].items() if v < 1} == {'L2-449093'}
    assert initial['without'].keys().isdisjoint(other['without'])
    for sample in (initial, replay):
        assert sample['opposite_signs'] == {'L2-288093': [1, -3], 'L2-407093': [1, -8]}
        assert set(sample['incomplete_direction']) == {'L2-318093', 'L2-355093', 'L2-395093'}
    assert other['opposite_signs'] == {'L2-434093': [-2, 3]}
    assert other['incomplete_direction'] == ['L2-429093']


def test_separate_decisions_and_matching_meter_required():
    data = json.loads((law.HERE/'registration'/'repeat.json').read_bytes())
    for row in data['decisions'].values():
        near, far = (row['decisions'][band] for band in ('near', 'far'))
        for i, truth in enumerate(row['truth'][:2]):
            assert near['calibrated'][i][0] < far['calibrated'][i][0]
            for band in (near, far):
                for reader in prefix.READERS:
                    mark = band[reader][i]
                    assert mark is None or mark[1] == truth
    # The far group recovers the joint word but lacks a separate first decision.
    case = data['decisions']['L2-429093']
    assert case['decisions']['far']['direction'][2][1] == case['truth'][2]
    assert decision_intervals.intervals(case, 'direction') is None
    data['cases']['L2-429093']['near']['labels'] += 1
    with pytest.raises(ValueError, match='L2-429093'):
        decision_intervals.compare(data['decisions'], data['cases'])


def checked_lags(record, launch, bits):
    assert record['launch'] == launch
    assert record['truth'][:2] == bits
    values = []
    for mode in ('calibrated', 'direction'):
        for group in ('near', 'far'):
            marks = record['decisions'][group][mode][:2]
            assert [bit for _, bit in marks] == bits
            values.append([lag for lag, _ in marks])
    return np.array(values)


def test_latency_proof_inputs_and_opposite_reversal():
    directory = law.HERE/'registration'
    base = json.loads((directory/'prefix.json').read_bytes())
    assert set(base) == {'spindle', 'javascript'}
    for arm in base.values():
        lags = checked_lags(arm['cases']['L2-407093'], [36, 88, 141], [0, 0])
        assert lags.tolist() == [[16, 17], [34, 36], [21, 26], [42, 39]]
    repeat_data = json.loads((directory/'repeat.json').read_bytes())
    lags = checked_lags(repeat_data['decisions']['L2-434093'], [8, 42, 90], [1, 0])
    assert lags.tolist() == [[23, 25], [36, 36], [31, 30], [41, 43]]
    assert np.diff(lags[1::2]-lags[::2]).ravel().tolist() == [-2, 3]


@pytest.mark.parametrize('change, minimum', [(None, 2.5), (0, 4), (1, 4.5)])
def test_minimum_wait_variation_from_raw_marks(change, minimum):
    # Optimize over the four individual common delays and the allowance.
    base = json.loads((law.HERE/'registration'/'prefix.json').read_bytes())
    lags = checked_lags(base['spindle']['cases']['L2-407093'], [36, 88, 141], [0, 0])
    bounds = [(0, x) for x in np.minimum(lags[:2], lags[2:]).flat] + [(0, None)]
    constraints = [[1, 0, -1, 0, 0], [0, 1, 0, -1, 0]]
    rhs = [0, 0]
    for i, (first, last) in enumerate(lags):
        diff = np.roll([-1, 1, 0, 0], 2*(i % 2))
        for sign in (-1, 1):
            constraints.append([*(sign*diff), -1])
            rhs.append(sign*(last-first))
    target = {} if change is None else dict(A_eq=[[1, -1, -1, 1, 0]], b_eq=[change])
    solution = linprog([0, 0, 0, 0, 1], A_ub=constraints, b_ub=rhs, bounds=bounds, **target)
    assert solution.success
    assert solution.fun == pytest.approx(minimum)
