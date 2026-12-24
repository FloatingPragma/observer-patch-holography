"""Audit detector assignments without using the learned bearings or fitted gains."""
from itertools import combinations
import json

import numpy as np

from . import delay_horizon as dh, delay_readings as dr


def pairings(ids):
    if not ids:
        yield []
    else:
        for i in ids[1:]:
            for rest in pairings([j for j in ids[1:] if j != i]):
                yield [(ids[0], i), *rest]


def test_all_pairings():
    db = json.loads((dr.HERE/'delay_readings.json').read_bytes())
    # Independent reading of the threshold from every primary loop contrast.
    rows = [q for k in dr.KEYS if k.startswith('L2-') for q in db[k]['questions']]
    labels = np.array([[abs(dr.detect(dr.events(np.array(d['reading'])), np.log(40*44)))
                        for d in q['loops']] for q in rows])
    cert = dh.run()['loops_observed']
    assert cert['separate'] == [3, 5, 9, 9]
    assert cert['bound']['error'] > 6.73 and cert['bound']['phase_if_exact'] < .01732
    assert cert['paired']['gap'] == 15
    assert cert['reversed_unknown']['gap'] == 7
    selected = cert['unknown']['rows']
    assert (cert['unknown']['early'], cert['unknown']['late']) == (10, 24)
    assert np.all((labels[selected, range(12)] >= 1) & (labels[selected, range(12)] <= 10))
    late = labels >= 24
    together = {(i, j): late[:, i] & late[:, j] for i, j in combinations(range(12), 2)}
    assert all(mask.any() for mask in together.values())
    for count, pairs in enumerate(pairings(list(range(12))), 1):
        possible = np.logical_or.reduce([together[p] for p in pairs])
        assert possible[selected].all()
    assert count == 10395


def test_censoring_and_compatible_times():
    tables = dh.run()
    assert [v['unknown']['gap'] for v in tables.values()] == [14, 16, 13, 6, 13, 8]
    assert tables['electric_observed']['separate'] == [None]*4
    # Without a second resolved visit an unknown partner cannot supply a late pair.
    missing = np.full((12, 12), 45)
    np.fill_diagonal(missing, 1)
    assert dh.witness(missing) is None
    # Each detector is early once. Its mate is late at that same question.
    x = np.full((12, 12), 12)
    ix = np.arange(12)
    x[ix, ix], x[ix, ix ^ 1] = 4, 20
    # With a linear clock each pair sums to 24. A sufficiently slow
    # exponential needs less than half a write to fit these labels.
    slow = .00001
    at = -np.log(1+slow*(12-x))/slow+12
    assert abs(at-x).max() < .001
    np.testing.assert_allclose(np.exp(-slow*at).reshape(12, 6, 2).sum(2), 2*np.exp(-12*slow))
    gap = dh.witness(x)['gap']
    assert gap == 8 and dh.bounds(gap, slow*np.log(3)/(2*np.pi))['error'] == 0.
