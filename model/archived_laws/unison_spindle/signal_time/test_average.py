"""Audit the mean-delay bound against a Gaussian density and the raw overlap."""
import json

import numpy as np
import pytest
from scipy.stats import multivariate_normal

from ..registration import local_turn
from . import average, repeat_mean, results, shift


def test_free_gain_inequality_and_gaussian_density():
    rng = np.random.default_rng(573)
    for count in (1, 4):
        raw = rng.normal(size=(2*count, 2*count))
        cov = raw@raw.T+np.eye(len(raw))
        weights = rng.uniform(-1., 1., count)
        gain = rng.uniform(-3., 3., count)
        gain[0] = 0.
        delay = rng.uniform(-3., 3., count)
        centre = np.column_stack([gain-1, gain*delay]).ravel()
        linear, a = average.quadratic(weights)
        bound = linear@centre-centre@a@centre
        slack = (1-gain)**2*(3*abs(weights)+delay*weights)
        assert weights@delay-bound == pytest.approx(slack.sum())
        root = np.linalg.cholesky(cov)
        error = rng.normal(size=len(raw))
        measured = (centre+root@error).reshape(-1, 2)+[1., 0.]
        scales, logs = average.scores(measured, weights, cov)
        for t, log in zip(scales, logs, strict=True):
            # Direct ratio of densities in noise coordinates, including
            # correlated measurements and the singularity nearest the grid.
            shifted = t*root.T@(linear-2*a@centre)
            narrowed = np.eye(len(raw))-2*t*(root.T@a@root)
            check = (multivariate_normal.logpdf(error, shifted, narrowed)
                     -multivariate_normal.logpdf(error, np.zeros(len(raw)), np.eye(len(raw))))
            assert log-t*bound == pytest.approx(check, abs=1.e-10)


def test_covariance_and_order_of_the_four_terms():
    rng = np.random.default_rng(299)
    raw = rng.normal(size=(4, 4))
    block = raw@raw.T
    v = np.stack([block[:2, :2], block[2:, 2:]])
    values = np.array([[1., 1.], [1., -2.]])
    row = values, v, None, 1, 1, True, block[:2, 2:]
    data = {1:(32, [row, row]), 2:(48, [row, row])}
    _, w, cov = average.measurements(data)
    np.testing.assert_array_equal(cov, np.kron(np.eye(4), block))
    np.testing.assert_allclose(w, np.r_[np.array([1., -1., -1., 1.])/64,
                                       np.array([1., -1., -1., 1.])/96])
    data[2][1][0] = (*row[:5], False, row[-1])
    np.testing.assert_allclose(average.interval(data), [-.3125, .3125])
    assert repeat_mean.mean([([1, 5], 32), ([-3, None], 48)]) == [-.015625, None]


def test_both_mean_comparisons():
    before = json.loads((results.HERE/'mixture.json').read_bytes())
    for arm in before.values():
        lo, hi = arm['free_gain']
        assert arm['mean_mark'] < lo < 0 < hi
    after = json.loads((results.HERE/'repeat_mean.json').read_bytes())
    assert after['omitted'].keys() | after['cases'].keys() == set(local_turn.KEYS)
    assert not (after['cases'].keys() & shift.decisions().keys())
    for name in ('standalone', 'alternate'):
        rows = []
        for key, row in after['cases'].items():
            first, second = row['labels']
            timing = row['timing']
            if name == 'alternate':
                timing = after['alternate'].get(key, timing)
            rows.append((timing['shift'], second-first))
        assert after['mean_mark'][name] == repeat_mean.mean(rows)
        lo, hi = after['free_gain'][name]
        assert lo < after['mean_mark'][name][0] <= after['mean_mark'][name][1] < 0 < hi
    assert len(after['cases']) == 34 and len(after['omitted']) == 254
    assert not after['alternate']
    assert not any(row['timing']['wrong'] for row in after['cases'].values())
