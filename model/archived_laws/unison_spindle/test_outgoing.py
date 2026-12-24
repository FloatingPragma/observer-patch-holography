"""Check the past-to-future kernel, hidden tails and independent midpoint contrast."""
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_legendre

from . import boundary, outgoing
from .test_thermal import MANIFEST, compare, saved


@pytest.mark.parametrize('rate',boundary.CURVATURE.values())
@pytest.mark.parametrize('degree',[1,2])
def test_direct_future_integral(rate,degree):
    T = 11
    H,F = outgoing.response(T,degree,rate)
    P = np.eye(T-1)-F@np.linalg.pinv(F)
    # Add an arbitrary later signal, invisible after nuisance projection.
    more = outgoing.response(T+6,degree,rate)[0][:T-1]
    assert np.allclose(P@more[:,T:],0.,atol=1.e-10)
    assert np.allclose(H,more[:,:T])
    for j in range(1,T):
        def integrand(s):
            c = 1-2*np.exp(-rate*(j+s-1))
            return (-1)**(degree+1)*eval_legendre(degree,c)*30*s*s*(1-s)**2
        assert H[0,j]==pytest.approx(quad(integrand,0,1)[0],abs=1.e-12)
    if rate==0:
        assert np.allclose(P@H,P@np.tri(T-1,T))


def test_one_signed_bracket_and_oscillating_control():
    # Alternating increments and a suitable future continuation put the
    # bracket at every midpoint. Solve independently for the required moment.
    q = .27
    m = (1+q)/2
    y = np.array([1.,-1.,1.,-1.,1.])
    E = -y
    assert np.allclose(E[:-1],m*np.diff(y)+q*E[1:])
    assert np.all(y[:-1]*y[1:]<=0)
    d = dict(close=np.tile(y[:,None],(1,3)),opening=np.tile(-y[:,None],(1,3)),
             j=np.tile(np.r_[y[0],np.diff(y)][:,None],(1,3)),loop=np.zeros((5,3)),
             alpha=np.ones(3),k=np.ones(3))
    assert outgoing.midpoint(d)['projection']==0.
    ramp = np.arange(5.)[:,None]*np.ones(3)
    d.update(close=ramp,opening=ramp-1,j=np.ones((5,3)))
    row = outgoing.midpoint(d)
    assert row['projection']>row['penalty']


def test_midpoint_direct_error_calibration():
    k = 'L2-6093'
    d = boundary.read(k,MANIFEST[k])
    n = len(d['j'])-1
    M = .5*(np.eye(n)+np.eye(n,k=1))[:-1]
    w = (np.eye(n-1)-1/(n-1))@M@d['opening'][1:,:3]
    variance = 3*M@M.T+np.eye(n-1)*d['alpha'][0]*d['k'][0]**2/12
    row = outgoing.midpoint(d)
    assert np.allclose(w.sum(0),0.)
    assert row['variance']==pytest.approx(np.sum(w*(variance@w)))
    assert row['projection']==pytest.approx(np.sum(w*(M@d['close'][:-1,:3])))
    assert row['penalty']==pytest.approx(.5*np.sum(abs(w*(d['j']-d['loop'])[1:-1,:3])))
    # Changing a whole column by a constant preserves the reading.
    compare(outgoing.midpoint(dict(d,close=d['close']+73)),row)


def test_all_outgoing():
    compare(outgoing.report(),saved('outgoing'))
