"""Analytic controls for LocalPull.lean. No observations are generated here."""
from math import pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad


def test_two_rims_cancel_unresolved_profile_moment():
    # Smooth compactly supported mass derivative. Integrate the spatial
    # volume change directly, separately from the weighted energy.
    a,eta,c = 3.,.7,.3
    def N(r):
        return sqrt(1-r*r)
    def m(r):
        t = min(r/c,1.)
        return .01*(4*t**3-3*t**4)
    def dm(r):
        t = min(r/c,1.)
        return .12*t**2*(1-t)/c
    def energy(r):
        return 4*eta*a*dm(r)/N(r)
    e = quad(lambda r:N(r)*energy(r),0,c)[0]
    def rim(r):
        s = 2*pi*a/r*quad(lambda x:(N(x)-N(r))*energy(x),0,c)[0]
        loss = 8*pi*a*a*N(r)/r*quad(lambda x:x*m(x)/N(x)**3,0,r,points=[c])[0]
        assert s==pytest.approx(eta*loss,abs=1e-11)
        return r*s/(2*pi*a)
    r,q = .45,.8
    inferred = (N(r)*rim(q)-N(q)*rim(r))/(N(r)-N(q))
    assert inferred==pytest.approx(e,abs=1e-12)
    assert inferred/(4*eta)==pytest.approx(a*m(q),abs=1e-12)


@pytest.mark.parametrize('cosmological',[0.,.12])
def test_spatial_data_allow_both_attraction_and_no_extra_pull(cosmological):
    R,mu,t,eta = 1.8,.03,16/9,.7
    k = cosmological/3
    f0 = 1-k*R*R
    df0 = -2*k*R
    def metric(eps):
        return f0-2*eps*mu/R
    def derivative(fun):
        h = 1.e-5
        return (fun(h)-fun(-h))/(2*h)
    for coupled in [True,False]:
        def lapse_gradient(eps):
            return (df0+2*eps*mu/R**2 if coupled else df0)/metric(eps)
        def inward(eps):
            return metric(eps)*lapse_gradient(eps)/2
        def pressure(eps):
            return metric(eps)-1+R*metric(eps)*lapse_gradient(eps)+cosmological*R**2
        u = 0.
        v = t*derivative(pressure)
        g = derivative(inward)
        assert g==pytest.approx(mu/R**2 if coupled else 0.,abs=1e-11)
        E = 4*eta*mu
        assert 4*eta*R**2*t*g==pytest.approx(t*E+2*eta*R*(v-(1+t)*u),abs=1e-9)
        assert v==pytest.approx(0. if coupled else -2*t*mu/R,abs=1e-10)
        assert np.isfinite(lapse_gradient(0.))
