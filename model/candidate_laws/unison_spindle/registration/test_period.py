"""Check electric integration, contact matching and the finite moment bound."""
import json

import numpy as np
import pytest
from scipy.stats import f

from .. import clock_trial as trial, law
from . import fresh, period, prefix, repeat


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
