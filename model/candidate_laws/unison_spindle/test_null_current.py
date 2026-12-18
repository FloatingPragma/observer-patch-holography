"""Direct positive-frequency integral, two electric observations and power checks."""
from math import pi

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import toeplitz
from scipy.stats import chi2

from . import boundary, incoming, null_current
from .test_thermal import MANIFEST, compare, saved


@pytest.mark.parametrize('rate',[0.,boundary.CURVATURE['hand']])
def test_independent_current_integrals(rate):
    u,w = np.polynomial.legendre.leggauss(96)
    x = (1+u)/2
    weights = w*21*x*x*(1-x)**2/2
    # Vacuum term by two integrations by parts of the log covariance.
    def singular(y):
        second = -42*(y-1)**3*(6*y**4+18*y**3+15*y**2-3*y-1)/5
        return 2*second*np.log(y)
    diag = quad(singular,0.,1.,epsabs=1.e-11,epsrel=1.e-11)[0]
    if rate:
        def planck(t):
            return 2*t*abs(weights@np.exp(1j*x*t))**2/np.expm1(2*pi*t/rate)
        diag += quad(planck,0.,25.,epsabs=1.e-12)[0]
    c = null_current.correlations(rate,5)
    assert c[0]==pytest.approx(diag,abs=5.e-10)
    for j in range(1,5):
        d = j+np.subtract.outer(x,x)
        kernel = rate**2/(2*np.sinh(rate*d/2))**2 if rate else 1/d**2
        assert c[j]==pytest.approx(-weights@kernel@weights,abs=1.e-9)


def test_cumulative_likelihood_against_increment_likelihood():
    key = 'L1-8092'
    d = boundary.read(key,MANIFEST[key])
    y,var = null_current.pair(d)
    size = len(y)
    L = np.tri(size)
    C = toeplitz(null_current.correlations(boundary.CURVATURE['hand'],size))
    r = null_current.blocks(key,d)[0]
    result = null_current.score([null_current.diagonal(r,C)])
    z = y[:,:3]-np.cumsum((d['j']-d['loop'])[:,:3],axis=0)
    V = np.diag(var)+d['alpha'][0]*d['k'][0]**2/3*(L@L.T)
    cost0 = np.sum(z*np.linalg.solve(V,z))
    for name,scale in null_current.GAINS.items():
        cov = V+scale*L@C@L.T
        cost = np.sum(z*np.linalg.solve(cov,z))
        gain = .5*(cost0-cost+3*(np.linalg.slogdet(V)[1]-np.linalg.slogdet(cov)[1]))
        assert result['models'][name]['gain']==pytest.approx(gain,abs=1.e-9)
        assert result['models'][name]['lower']==pytest.approx(chi2.cdf(cost,z.size))


def test_projection_uses_only_predictor():
    key = 'L1-6092'
    d = boundary.read(key,MANIFEST[key])
    y,v = null_current.pair(d)
    D = np.diff(np.eye(len(y)),axis=0,prepend=np.zeros((1,len(y))))
    x = d['j']-d['loop']
    w = np.linalg.solve(D@np.diag(v)@D.T,x)
    a = incoming.panel(d)['weighted']
    assert np.allclose(a,[np.sum(w*(D@y)),np.sum(w*x),np.sum(w*w)])
    assert a[1]==pytest.approx(np.sum(np.cumsum(x,axis=0)**2/v[:,None]))
    assert a[0]==pytest.approx(np.sum(np.cumsum(x,axis=0)*y/v[:,None]))
    q = incoming.panel(dict(d,close=2*d['close'],opening=2*d['opening']))['weighted']
    assert np.allclose(q,a*[2.,1.,1.])


def test_incoming_receipts():
    compare(incoming.report(),saved('incoming'))
    compare(null_current.report(),saved('null_current'))
