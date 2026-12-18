"""Check affine weights, the improved stress and optical response separately."""
from math import exp

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp
from scipy.stats import norm

from . import boundary, focusing
from .test_thermal import compare, saved


@pytest.mark.parametrize('K',[boundary.CURVATURE['hand'],.0001])
def test_affine_weights(K):
    d = focusing.scales(K)
    assert d['affine_span']==pytest.approx(quad(lambda s:exp(-K*s),0.,1.)[0])
    assert d['minimum']==pytest.approx(K*K/d['affine_span'])
    def integrand(t):
        s = -np.log1p(-K*t)/K
        return (30*K*s*s*(1-s)**2/(1-K*t))**2
    direct = quad(integrand,0.,d['affine_span'],epsabs=1.e-20)[0]
    assert d['smooth']==pytest.approx(direct,rel=1.e-9,abs=1.e-17)
    assert d['smooth']>d['minimum']>0.


def test_control_pencil():
    # A numerical check of the implication only, with no use of packet data.
    K = boundary.CURVATURE['hand']
    g = .001
    impulse = .35
    def stress(s):
        phi = K*(-.28+impulse*s**3*(10-15*s+6*s*s))
        w = 30*s*s*(1-s)**2
        dw = 60*s*(1-s)*(1-2*s)
        speed = K*impulse*exp(K*s)*w
        acc = K*impulse*exp(2*K*s)*(dw+K*w)
        F = 1-g*phi**2/6
        assert F>.99
        ricci = g*((2/3)*speed**2-phi*acc/3)/F
        check = g*speed**2/F+(g*phi*speed/(3*F))**2
        return ricci,check
    left,right = [quad(lambda s:exp(-K*s)*stress(s)[j],0.,1.)[0] for j in range(2)]
    assert left==pytest.approx(right,abs=2.e-13)
    def optical(s,y):
        return [-exp(-K*s)*(stress(s)[0]+.5*y[0]**2)]
    result = solve_ivp(optical,(0.,1.),[0.],rtol=1.e-10,atol=1.e-13)
    assert result.success
    assert -result.y[0,-1]>left>g*focusing.scales(K)['smooth']*impulse**2
    # Without stationary endpoints a convex profile can have negative integral.
    assert quad(lambda t:(2/3)*(2*t)**2-(1+t*t)*2/3,0.,.5)[0]<0.


def test_family_bound():
    d = focusing.report()
    compare(d,saved('focusing'))
    assert norm.sf(d['z'])*len(d['measurements'])==pytest.approx(.05)
    assert d['cancellation']['lower_power']==0.
    assert sum(x['lower_power']>0 for k,x in d['measurements'].items() if k!='all')==6
    assert d['measurements']['all']['lower_drop_per_coupling']['slow']['minimum']>0.
    with pytest.raises(ValueError):
        focusing.scales(0.)
