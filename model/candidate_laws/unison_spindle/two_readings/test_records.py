"""Audit the saved detector statistics without needing a Collider installation."""

import json
from math import erfc, exp, factorial, sqrt

import numpy as np
from scipy.linalg import eigvalsh

from ..paired_signals.standalone import KERNEL
from . import panel, phase, spectrum, study, symmetry


def near(x, y):
    np.testing.assert_allclose(x, y, atol=0., rtol=2.e-9)


def upper(x, df):
    return exp(-x/2)*sum((x/2)**j/factorial(j) for j in range(df//2))


def check_rank(r, result, rank, df):
    s = np.linalg.svd(r, compute_uv=False)
    score = np.sum(s[rank:]**2)
    assert result['df'] == df
    near(result['singular'], s)
    near(result['score'], score)
    near(result['tail'], upper(score, df))


def check_normal(r, cov, test):
    # Work in the original coordinates and solve the generalized eigenproblem.
    # This avoids using the reader's Cholesky basis or its grid search.
    sign = np.sign(r[0, 0]*r[0, 3]-r[0, 1]*r[0, 2])
    assert sign == test['sign']
    smallest = min(np.linalg.svd(r[0].reshape(2, 2), compute_uv=False))
    error = smallest**2/max(eigvalsh(cov))
    near(test['error'], error)
    near(test['sign_tail'], upper(error, 4))
    form = symmetry.J/max(abs(eigvalsh(symmetry.J, cov)))
    k = test['multiplier']
    assert 0 <= k <= 4096
    pencil = r.T@r-k*sign*form
    score = max(0., min(eigvalsh(pencil, cov)))
    near(test['score'], score)
    near(test['direction_tail'], upper(score, 8))
    # A positive semidefinite difference certifies this lower bound.
    assert min(eigvalsh(pencil-score*cov)) > -1.e-9


def check_mixed(r, cov, test):
    y = r[:, 1:3]
    score = np.trace(y@np.linalg.solve(cov[1:3, 1:3], y.T))
    assert test['df'] == y.size
    near(test['score'], score)
    near(test['tail'], upper(score, y.size))


def test_recorded_panel():
    one, two, three = [json.loads(p.read_bytes()) for p in
                       (study.RECEIPT, phase.RECEIPT, symmetry.RECEIPT)]
    assert one['kernel'] == KERNEL
    assert len(panel.KEYS) == len(set(panel.KEYS)) == 384
    assert one['manifests'] == two['manifests']
    assert set(one['manifests']) == {'spindle', 'loom'}
    assert one['omitted'] == two['omitted']
    assert set(one['omitted']) <= set(panel.KEYS)
    assert all(t < panel.WIDTH for t in one['omitted'].values())
    assert one['complete'] == two['complete'] == 384-len(one['omitted'])
    draws = one['fixed_signs']
    assert draws['total'] == 2000
    near(np.array(draws['at_least'])/2000, draws['tail'])
    for k in ('aligned', 'delayed'):
        score = two[k]['score']
        near(two[k]['tail'], min(1., 2*exp(-score**2/2)))
    for k, data in [('local', one), ('distant', one),
                    ('electric', two), ('transfers', two)]:
        result = data[k]
        r = np.array(result['projections'])
        assert r.shape == (8, 2, 2)
        if k != 'distant':
            near(r[0], one['local']['projections'][0])
            check_rank(r.reshape(8, 4), result['common'], 2, 12)
            check_normal(r.reshape(8, 4), np.eye(4), three[k])
        if k == 'local':
            for j in (0, 1, 5):
                check_rank(r[j], result['single'][str(j)], 1, 2)
        if k in ('local', 'distant'):
            error = np.sum((r[0]-result['expected'])**2)
            near(result['first_error'], error)
            near(result['first_tail'], upper(error, 4))
        check_rank(r[3:].sum(axis=0)/sqrt(5), result['late'], 1, 2)
    x = two['spatial']
    assert x['dimension'] == 324 and x['inverse_norm'] < 36.
    cov = np.array(x['covariance'])
    assert min(eigvalsh(cov)) > 0.
    first = np.array(x['original']['values'][:1])
    check_mixed(first, cov, x['mixed'])
    for i, p in zip((0, 3), x['positive'], strict=True):
        near(p, erfc(first[0, i]/sqrt(2*cov[i, i]))/2)
    for k in ('original', 'aligned'):
        r = np.array(x[k]['values'])
        near(r[:1], first)
        check_mixed(r[1:], cov, x[k]['mixed'])
        check_normal(r, cov, three[k])
        # Singular values by a symmetric covariance eigenbasis.
        d, q = np.linalg.eigh(cov)
        check_rank(r@q/np.sqrt(d), x[k]['common'], 2, 12)
        for name, (h, v) in spectrum.CHECKS.items():
            entry = x['spectrum'][k][name]
            pred = h@r[:, ::3]@v/np.linalg.norm(h)
            se = sqrt(v@cov[::3, ::3]@v)
            near(entry['projection'], pred)
            near(entry['meter_se'], se)
            near(entry['score'], pred/se)
            near(entry['tail'], erfc(-pred/se/sqrt(2))/2)
            assert entry['jackknife'] > 0
    study.compare(symmetry.analyse(one, two), three)
