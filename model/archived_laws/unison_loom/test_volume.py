"""Independent detector moments, Fisher volume and reader calibrations."""
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import norm

from . import volume as vol
from .rim import GAIN, H0, OFFSET, Q0, S, SLOPE, V0, response, threshold


def test_conditional_gaussian_moments():
    for v in [0.,.19,V0,1.]:
        for j in [1,2]:
            def part(mu):
                def integrand(x):
                    return norm.pdf(x)*np.exp(-j*(x+np.sqrt(S)*mu)**2/2)
                return quad(integrand,-12.,12.,epsabs=1e-12)[0]
            assert part(2*np.sqrt(1-v))*part(0) == pytest.approx(response(v,j),abs=1e-11)
    assert threshold(Q0,H0)==pytest.approx(.5)
    assert threshold(0,0)==threshold(0,1)
    assert 0<threshold(1,0)<threshold(1,1)<1


def test_probit_is_posterior_from_one_side():
    for m in [1.,2.]:
        for d in [-2.,0.,1.,3.]:
            def joint(z):
                return norm.pdf(z)*norm.pdf((d-z)/np.sqrt(m))/np.sqrt(m)
            yes = quad(joint,0,12)[0]
            all_ = quad(joint,-12,12)[0]
            assert yes/all_==pytest.approx(norm.cdf(d/np.sqrt(m*(1+m))),abs=1e-11)


def test_stock_and_tangent():
    for q in (0.,.2,Q0,1.):
        for v in (0.,.2,V0,.7,1.):
            p = threshold(q,response(v))
            residual = p-.5-SLOPE*(q*v-Q0*V0)
            assert residual==pytest.approx(GAIN*q*(response(v)-H0-S*H0*(v-V0)),abs=1e-14)
            assert residual>=-1e-14
            gap = vol.entropy(.5)-vol.entropy(p)-SLOPE*np.log(4)*(q*v-Q0*V0)
            if (q,v)==(Q0,V0):
                assert abs(gap)<1e-14
            else:
                assert gap>0


def test_fisher_volume_integral_and_radius_control():
    for q in (.45,Q0,.6):
        v = vol.matched(q)
        true = quad(lambda t: 4*np.pi*q**1.5*t*t/np.sqrt(1-t*t),0,np.sqrt(v))[0]
        assert true==pytest.approx(vol.volume(Q0,V0),abs=1e-12)
    assert abs(vol.rate(False)["volume"])<1e-8
    assert vol.rate(True)["volume"]<-1
    for fixed in [True,False]:
        phi = V0 if fixed else vol.contraction(V0)
        d = vol.rate(fixed)
        assert d["qv"]==pytest.approx(-phi,abs=2e-9)
        assert d["S"]==pytest.approx(SLOPE*np.log(4)*phi,abs=2e-9)
        assert d["S"]==pytest.approx(-d["K"],abs=2e-9)


def test_forecast_recovers_calibration_without_fitting_area():
    t = np.zeros((10,13))
    t[:,7] = 1
    t[:,8] = np.linspace(0,1,len(t))
    t[:,9] = response(t[:,8])
    data = vol.evidence(t)
    assert data["response_amplitude"]["value"]==pytest.approx(1.)
    for name,fixed in (("matched",False),("fixed",True)):
        result = data["inferred_minus_K_rate_"+name]
        assert result["value"]==pytest.approx(-vol.rate(fixed)["K"],abs=2e-9)
        assert result["nominal_radius95"]>result["se"]>0
    t[:,9] = OFFSET
    flat = vol.evidence(t)
    assert flat["fixed_minus_matched"]["value"]==pytest.approx(0.,abs=1e-13)
