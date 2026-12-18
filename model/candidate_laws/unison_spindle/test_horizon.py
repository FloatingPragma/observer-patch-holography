"""Recover the interior using a different integral and check the axis bound."""
from math import cosh, log, sinh, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_legendre

from ..unison_loom import surface
from . import boundary, horizon
from .test_thermal import compare, saved


@pytest.mark.parametrize('rate',[0.,.0001,horizon.K])
@pytest.mark.parametrize('degree',[1,2])
def test_angular_average_and_horizon_limit(rate,degree):
    # Independent angular average of waves on planes. Split at pulse joins.
    x,t = 1.3,2.29
    a = sinh(rate*x)/rate if rate else x
    z = cosh(rate*x)
    X = np.array([-.2,.4,-1.,1.7,.3])
    def integrand(c):
        r = z-rate*a*c
        v = t-log(r)/rate if rate else t+x*c
        s = v-int(v)
        return a/r*eval_legendre(degree,c)*X[int(v)]*30*s**2*(1-s)**2
    cuts = [(z-np.exp(rate*(t-i)))/(rate*a) if rate else (i-t)/x for i in (1,2,3)]
    expected = quad(integrand,-1.,1.,points=cuts,epsabs=2.e-11)[0]
    assert horizon.propagate(degree,rate,x,t,len(X))@X==pytest.approx(expected,abs=2.e-10)
    if rate==horizon.K:
        # At fixed advanced endpoint move a compact packet to large radius.
        response = horizon.propagate(degree,rate,12.,12.,24)
        assert np.allclose(response[18:],1.,atol=1.e-12,rtol=1.e-12)
    with pytest.raises(ValueError):
        horizon.propagate(degree,rate,x,t,3)


def test_clock_trends_are_removed():
    t = np.arange(45.)
    X = np.column_stack([np.sin(.4*i*t) for i in range(1,9)])
    for rate in boundary.CURVATURE.values():
        for degree in (1,2):
            U = horizon.templates(X,degree,rate)
            assert np.allclose(U.T@U,np.eye(8))
            for i in range(degree+1):
                nuisance = np.exp(-rate*t*i) if rate else t**i
                assert np.linalg.norm(U.T@nuisance)<1.e-10


def test_orientation_and_axis_lower_bound():
    points = horizon.axes(31)[::4]
    H = surface.harmonics(points)
    basis = horizon.tensors(np.eye(5))
    assert np.allclose(np.einsum('ti,kij,tj->tk',points,basis,points)*sqrt(15/2),H[:,3:])
    assert np.allclose(np.einsum('kij,lij->kl',basis,basis),np.eye(5))
    x,y = H[:8,:3],H[:8,3:]
    grid = horizon.axes(32)
    q = horizon.tensors(y)
    def direct(n):
        return np.sum((x@n)**2)+2*np.sum(((q@n)@(np.eye(3)-np.outer(n,n)))**2)
    row = horizon.direction(x,y,horizon.monomials(grid))
    assert row['best']==pytest.approx(min(map(direct,grid)))
    assert row['lower']<=min(map(direct,points))
    # An axis with a vanishing derivative may still have a diagonal Hessian.
    y[:,1:3]=0.
    x[:,2]=0.
    test = horizon.direction(x,y,horizon.monomials(grid))
    assert test['lower']==0. and test['zero']>0.


def test_replay_horizon():
    compare(horizon.report(),saved('horizon'))
