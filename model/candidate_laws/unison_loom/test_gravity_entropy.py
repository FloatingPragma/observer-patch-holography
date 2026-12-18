"""Numerical checks independent of the series argument in GRAVITY_ENTROPY.md."""
import json

import numpy as np
from scipy.integrate import quad

from . import gravity_entropy as g, volume


def test_threshold_domain_and_shared_gain():
    h = np.linspace(0., 1., 251)
    for w in np.linspace(0., 1., 103):
        for f in [0, 1]:
            for p in (g.probability(w, f, h), g.probability(w, f, h, h*h)):
                assert 0 < p.min() and p.max() < 1
        np.testing.assert_allclose(g.probability(g.V0, .6, h), g.rim.threshold(.6, h),
                                   atol=1e-14, rtol=0)
        for two in [False, True]:
            def p(q, v):
                return g.probability(w, q, g.response(v), g.response(v, 2) if two else None)
            assert abs(p(g.Q0, w)-.5) < 1.e-14
            step = 1e-5
            slope = (p(g.Q0+step, w-step)-p(g.Q0-step, w+step))/(2*step)
            assert abs(slope-g.K*g.S*(w-g.Q0)) < 2e-10


def test_weight_and_matched_entropy_variation():
    a = np.sqrt(g.Q0)
    for w in g.RADII:
        chi = np.arcsin(np.sqrt(w))
        integral = quad(lambda t: (4*np.pi*a**4*np.sin(t)**2 *
                                    (np.cos(t)-np.cos(chi))/np.sin(chi)), 0, chi)[0]
        row = g.slopes(w)
        assert abs(row['curved_coefficient']/integral-1) < 1e-9
        assert abs(-row['matched_area_slope']/integral-3/g.Q0**2) < 1e-8
        for two in [False, True]:
            def entropy(q):
                v = g.matched(q, w)
                assert abs(volume.volume(g.Q0, w)-volume.volume(q, v)) < 1e-13
                p = g.probability(w, q, g.response(v), g.response(v, 2) if two else None)
                return volume.entropy(p)
            slope = (entropy(g.Q0-1e-5)-entropy(g.Q0+1e-5))/2e-5
            assert abs(slope-row['matched_entropy_slope']) < 1e-9
    assert abs(g.slopes(g.V0)['original_normalized_error']) < 1e-10
    assert g.slopes(1/256)['original_normalized_error'] > 1e5


def test_signed_finite_changes():
    for q in [1/3, 3/4]:
        a, b = [g.change(q, w) for w in [1/64, 1/256]]
        assert abs(b['area_signal'] - b['curvature_contrast']) < .004
        assert abs(b['one']['residual']-b['one_limit']) < .006
        assert abs(b['one_limit']+5/6) < 1.e-12
        assert abs(b['two']['residual']) < .001
        for w in g.RADII:
            pair = g.change(q, w)['two']
            assert abs(pair['residual']) <= pair['normalized_bound']
        assert .20 < b['two']['residual']/a['two']['residual'] < .3


def test_replay_and_original_flag():
    report = g.audit()
    saved = json.loads((g.HERE/'gravity_entropy.json').read_text())
    assert report['matched_deliveries'] == saved['matched_deliveries']
    for key, panel in report['observed'].items():
        for row, old in zip(panel['radii'], saved['observed'][key]['radii'], strict=True):
            for label in ('one', 'two'):
                for field, value in row[label].items():
                    assert abs(value-old[label][field]) < 1e-8
    l2 = report['observed']['L2']
    assert l2['admitted'] == 986 and l2['radii'][0]['one']['blanks'] == 1035
    assert l2['radii'][-1]['admitted_inside'] == 1
