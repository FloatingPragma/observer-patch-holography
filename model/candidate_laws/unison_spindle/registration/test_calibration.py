"""Check blind angle learning, transport ages and out-of-sample alternatives."""
import json

import numpy as np
import pytest

from .. import clock, clock_trial as trial, law
from . import calibrate, fresh, predict, replay, split


def test_linear_decomposition_uses_only_one_label_ages():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(law.HERE, key, entry)
    d, tags = calibrate.records(info, tape, h)
    with pytest.raises(ValueError):
        calibrate.design(d)
    row = d[d['age'] == 1]
    a, X = calibrate.design(row)
    for x, y in [(.74, .11), (.22, 4.1), (0., 0.)]:
        terms = np.exp(-1j*np.array([x, y, x-y]))
        beta = np.c_[terms.real, terms.imag].ravel()
        p = a+X@beta
        np.testing.assert_allclose(p, abs(clock.amplitude(row, x, y))**2, atol=1.e-13)
    # Withhold the outcomes even while fitting an empirical pair of angles.
    np.testing.assert_array_equal(d['plus'], np.ones(len(d), bool))
    use = tags[:, 1] != 0
    data = d[use]
    answers = h[data['write']-1, data['receiver']] > 0
    rate, alt = (.71, 1.21), (.13, .57)
    result = predict.score(data, tags[use], answers, rate, alt)
    data['plus'] = answers
    lr = clock.score(data, *rate)-clock.score(data, *alt)
    assert result['all']['log_advantage']['other'] == pytest.approx(lr)
    assert result['first']['log_advantage']['wait'] == 0.
    flipped = predict.score(data, tags[use], answers, rate, alt)
    assert result == flipped
    assert result['all']['count'] == result['vacancy']['count']+result['double']['count']
    direct = replay.direct(info, tape, np.array([rate, alt]))
    for i, a in enumerate((rate, alt)):
        np.testing.assert_allclose(direct[:, i], predict.predict(data, a), atol=1.e-7, rtol=0.)


def test_projected_torus_and_derivatives():
    key = 'L2-7093'
    entry = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(law.HERE, key, entry)
    d, _ = calibrate.records(info, tape, h)
    W = split.weights(d, (.74, .11))
    np.testing.assert_allclose(np.linalg.norm(W, axis=1), 1., atol=1.e-12)
    C = split.coefficients(d, W)
    x, y = np.array([.1, 1., 1., 1., 5.]), np.array([.19, .23, .79, .84, 5.9])
    val, dx, dy = split.evaluate(C, x, y)

    def projected(a, b):
        return W@(abs(clock.amplitude(d, a, b))**2)

    for k, (a, b) in enumerate(zip(x, y, strict=True)):
        np.testing.assert_allclose(val[:, k], projected(a, b), atol=1.e-11, rtol=0.)
        u = (projected(a+1.e-6, b)-projected(a-1.e-6, b))/2.e-6
        v = (projected(a, b+1.e-6)-projected(a, b-1.e-6))/2.e-6
        np.testing.assert_allclose(dx[:, k], u, atol=1.e-7, rtol=0.)
        np.testing.assert_allclose(dy[:, k], v, atol=1.e-7, rtol=0.)
    # Give a cell an exact solution near a corner and check every subdivision.
    C[:, 0, 0] -= projected(.001, 6.28)
    for depth in range(1, split.DEPTH+1):
        r = np.pi/2**depth
        candidate = np.floor(np.array([[.001, 6.28]])/(2*r)).astype(int)
        assert len(split.allowed(C, candidate, r, 0.)) == 1


def test_fit_recovers_six_coefficients_without_unit_or_ratio_constraints():
    rng = np.random.default_rng(907)
    data = np.zeros(15000, dtype=clock.DTYPE)
    data['age'] = 1
    v = np.exp(2j*np.pi*rng.random((3, len(data))))/3
    data['poly'][:, 0], data['poly'][:, 1], data['high'] = v
    x, y = 1.24, 4.08
    z = np.exp(-1j*np.array([x, y, x-y]))
    data['plus'] = rng.random(len(data)) < predict.predict(data, (x, y))
    fit = calibrate.fit(data)
    beta = np.c_[z.real, z.imag].ravel()
    assert np.all(abs(fit['coefficients']-beta) <= fit['radius'])
    assert np.all(abs(np.angle(np.exp(1j*np.array(fit['angles']))*z)) <= fit['half_width'])
    data['high'] = 0.
    with pytest.raises(ValueError):
        calibrate.fit(data)


def test_controlled_sample_and_calibration_have_distinct_preparations():
    prior = json.loads((calibrate.read.HERE/'native.json').read_bytes())
    assert len(set(fresh.KEYS)) == 48
    assert set(fresh.KEYS).isdisjoint(prior['cases'])
    training = json.loads((predict.HERE/'learned.json').read_bytes())
    for arm in fresh.ARMS:
        row = training[arm]
        assert row['rank'] == 6 and row['n'] == 49639
        z = np.exp(-1j*np.array(row['angles']))
        discrepancy = abs(z[0]*z[1].conj()-z[2])
        assert discrepancy <= sum(row['half_width'])
        assert row['constant']['n'] == 169040
        assert row['constant']['log_improvement'] > 0.


def test_fresh_results_and_the_common_pair_witness():
    def load(name):
        return json.loads((predict.HERE/(name+'.json')).read_bytes())

    record, cover, check = map(load, ('predictions', 'split', 'replay'))
    assert list(record['counts']) == fresh.KEYS
    assert sum(record['counts'].values()) == check['n'] == 33233
    assert max(check['max_probability_difference']) < 3.22e-10
    for arm in fresh.ARMS:
        panels = cover[arm]
        assert panels['double']['n']+panels['vacancy']['n'] == check['n']
        for name in ('unit', 'double', 'vacancy'):
            assert panels[name]['boxes'] > 0
            assert panels[name]['learned_fraction_of_limit'] < 1.
        for name in ('vacancy_minus_unit', 'double_minus_unit', 'double_minus_vacancy'):
            assert all(a < 0 < b for a, b in panels[name])
        for item in record[arm].values():
            groups = item['groups']
            assert groups['all']['count'] == check['n']
            assert groups['first']['log_advantage']['wait'] == 0.
            assert groups['different_wait']['count'] == 22379
            assert groups['all']['log_advantage']['wait'] > 1000.
            assert groups['all']['against_forecast'] < np.log(1000)
            assert (item['low']['log_against_stop'] > np.log(1000)) == (arm == 'spindle')
