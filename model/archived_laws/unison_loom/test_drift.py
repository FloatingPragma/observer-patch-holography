"""Check the selector, trace projection and interpolation on delivered packets."""
import json

import numpy as np
import pytest
from scipy.linalg import expm

from . import drift_test as d


def test_two_writes_and_drift_only():
    key = 'L1-7092'
    info,tape,hands,receipts = d.receive(d.HERE/'records'/key)
    saved = json.loads((d.HERE/'drift_test.json').read_text())
    assert receipts[0]['active_sha256'] == saved['panels'][key]['active_sha256']
    opening = tape['lo'][0]-tape['hi'][0]
    C,mesh,z,U,E = d.initial(info,opening)
    obs = d.measured(info,tape)
    assert np.max(abs(C[:,obs['keep']]).sum(axis=1)) == 1
    assert np.flatnonzero(obs['keep']).tolist() == saved['panels'][key]['disjoint']
    model = d.predicted(info,opening)
    regular = d.reader.replay(info,tape,hands,stop=2)
    np.testing.assert_allclose(regular['electric'][0]@C,model['r'],atol=1e-12)
    b = regular['loop'][1,:,2]+1j*regular['loop'][1,:,3]
    np.testing.assert_allclose(b,model[d.REFERENCE],atol=1e-12)
    probe = 0.218
    links = U@np.stack([expm(probe*x) for x in E])
    trace = d.reader.loops_and_gradient(mesh,links)[0]
    direct = trace[:,2]+1j*trace[:,3]
    i = np.searchsorted(d.KNOTS,probe)
    delta = d.KNOTS[i]-d.KNOTS[i-1]
    f = (probe-d.KNOTS[i-1])/delta
    estimate = model['curves'][:,i-1:i+1]@np.array([1-f,f])
    assert np.all(abs(estimate-direct) <= model['curvature']*delta**2/8+1.e-12)
    # Tamper only with the second trace, leaving first inputs and controls fixed.
    tamper = {**tape,'rate':tape['rate'].copy()}
    tamper['rate'][1,:,2:] *= -1
    other = d.measured(info,tamper)
    for field in ['phi','close','select','variance','keep']:
        np.testing.assert_array_equal(obs[field],other[field])
    np.testing.assert_array_equal(obs['b'],-other['b'])
    assert d.signs(obs,0.) == d.signs(other,0.)
    assert d.full(obs,model,d.REFERENCE)['z'] != d.full(other,model,d.REFERENCE)['z']


def test_null_symmetry_and_power_quadrature():
    mean = np.array([0.,.75,1.6,2.])
    sd = np.sqrt(18.)*np.array([1/6,0.,-1/3,1/3])
    select = np.array([1,-1,-1,1])
    p = d.success(mean,np.zeros(4),sd,select)
    np.testing.assert_allclose(p,.5,atol=1.e-12)
    shifted = np.array([.2,.7,.5,-1.2])
    p = d.success(mean,shifted,sd,select)
    q = d.success(mean,shifted,sd,select,128)
    np.testing.assert_allclose(p,q,atol=2.e-6,rtol=0.)
    assert p[0] == pytest.approx(.5)
    np.testing.assert_allclose(p+d.success(mean,shifted,sd,-select),1.)


def test_saved_controls():
    report = json.loads((d.HERE/'drift_test.json').read_text())
    controls = report['pooled']['comparisons']
    assert report['pooled']['rings'] == 816
    for row in controls:
        assert row['signs']['n'] == 216
        assert row['signs']['p'] > d.ALPHA
        if row['d'] == d.REFERENCE:
            assert row['full']['upper'] == pytest.approx(.24951325,abs=1.e-6)
        else:
            assert row['full']['p'] < d.ALPHA
    assert any(a <= d.REFERENCE <= b for a,b in report['pooled']['exploratory']['outer'])
