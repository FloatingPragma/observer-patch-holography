"""Independent tests of slopes, detector errors and the setting-only prediction."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.stats import norm

from model.candidate_laws.unison_dwell.read import receive
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_spindle.independent_rim import (
    audit, estimate as e, opening, reports,
)


def test_laplace_moments_and_orthogonal_readers():
    matrix = np.array(e.split(*np.eye(2)))
    np.testing.assert_allclose(3*matrix@matrix.T, np.diag([4.5, 9.]), atol=1.e-14)
    for v in [0., .15, e.W, .87, 1.]:
        a = 2*np.sqrt(1-v)
        for noise in (4.5, 9.):
            for k in (1, 2):
                def integrand(t):
                    return norm.pdf(t)*np.exp(-k*(a+np.sqrt(noise)*t)**2/3)
                expected = quad(integrand, -np.inf, np.inf, epsabs=1.e-13)[0]
                np.testing.assert_allclose(expected, e.response(v, k, noise), atol=1.e-12, rtol=0.)
        np.testing.assert_allclose(e.rim.response(v), e.response(v))
        np.testing.assert_allclose(e.volume_slope(e.W, 1.), 0., atol=1.e-15)


def test_nominal_shapes_and_controls():
    v = np.linspace(.001, .999, 300)
    fit = e.infer(v, e.response(v), v)
    assert abs(fit['openness_loss']['value']-e.EXCHANGE*e.PHI) < 1.e-14
    assert abs(fit['area_loss']['value']-e.PHI) < 1.e-14
    assert abs(fit['difference_nats']['value']) < 1.e-14
    frozen = e.infer(v, np.full_like(v, e.rim.H0), np.full_like(v, e.W))
    assert abs(frozen['area_loss']['value']-e.W) < 1.e-14
    assert abs(frozen['openness_loss']['value']-e.EXCHANGE*e.W) < 1.e-14


def test_precision_trade_and_overflow():
    for c in (.25, .6, 1/np.sqrt(2), .75, .9):
        d, other = 3*(1+c*c), 3*(1+1/c**2)
        peak = .5*np.sqrt(6/(6-d))
        np.testing.assert_allclose((d-3)*(other-3), 9.)
        assert (peak > 1+1.e-12) == (other < 9-1.e-12)
        for a in (-1.9, 0., 1.65):
            def integrand(t):
                return norm.pdf(t)*peak*np.exp(-(a+np.sqrt(d)*t)**2/(2*(6-d)))
            observed = quad(integrand, -np.inf, np.inf, epsabs=1.e-13)[0]
            np.testing.assert_allclose(observed, .5*np.exp(-a*a/12), atol=1.e-11, rtol=0.)


def test_volume_projection():
    z = e.Contrast(.55, .0003, .0001)
    gain = e.Contrast(1.3, .001, .0004)
    interval = e.volume_limits(z, gain)['interval95']
    for b in (gain.value-gain.radius(.025), gain.value+gain.radius(.025)):
        trial = z.value+z.radius(.025)*np.linspace(-1., 1., 10001)
        values = e.volume_slope(trial, b)
        assert interval[0] <= values.min()+1.e-12
        assert interval[1] >= values.max()-1.e-12
    assert e.volume_limits(e.Contrast(.01, 1., .01), gain) is None


def test_first_admission_and_withheld_readings():
    info, tape, signs, _ = receive(clock.HERE/'records/L2-6093')
    retained, _, _ = reports.sample(info, tape, signs != 0)
    opening.verify(info, tape, retained[retained['label'] == 1])
    other = dict(tape, rate=np.zeros_like(tape['rate']))
    blank, _, _ = reports.sample(info, other, signs != 0)
    for name in retained.dtype.names:
        if name in ('x', 'y'):
            assert not blank[name].any() and retained[name].any()
        else:
            np.testing.assert_array_equal(retained[name], blank[name])
    ref = e.audit(retained)
    comparisons = audit.sensitivity(retained[retained['accept']])
    for key in ('openness_loss', 'area_loss', 'z_gain', 'h_gain'):
        for stat in ('value', 'se', 'radius95'):
            assert abs(ref[key][stat]-comparisons[key][stat]) < 1.e-11


def test_preserve_misses_and_simultaneous_limits():
    path = Path(__file__).parent
    original = json.loads((path/'study.json').read_bytes())['panels']
    checks = json.loads((path/'audit.json').read_bytes())
    misses = set()
    for panel, results in checks.items():
        for label in ('opening', 'all'):
            for key in ('h_gain', 'z_gain'):
                c = original[panel][label][key]
                if abs(c['value']-1) > c['radius95']:
                    misses.add((panel, label, key))
                assert abs(c['value']-1) < results[label][key]['family12']
        for field in ('openness_loss', 'area_loss'):
            r = results['all'][field]
            assert r['value'] > r['family24']
    assert misses == {('0', 'opening', 'h_gain'), ('pooled', 'opening', 'h_gain'),
                      ('pooled', 'all', 'z_gain')}
    sample = original['pooled']['all']
    assert sample['admitted'] == 406352
    product = sample['controls']['independent_product']
    reused = sample['controls']['shared_product']
    assert abs(product['value']) < product['radius95']
    assert reused['value']-reused['radius95'] > .5
