"""Independent wave, aperture, covariance and duration checks on delivered records."""
from math import cos, cosh, sinh

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import eval_legendre

from . import boundary, memory_range, shell_wave
from .test_thermal import compare, saved


@pytest.mark.parametrize('degree',[1,2])
@pytest.mark.parametrize('rate',[0.,boundary.CURVATURE['hand']])
def test_regular_wave_in_frequency_space(degree,rate):
    b = boundary.geometry(2,rate)[0]
    S = sinh(rate*b)/rate if rate else b
    omega = 1.42
    def value(x):
        def integrand(t):
            base = ((cosh(rate*x)-cosh(rate*t))/(rate*sinh(rate*x))
                    if rate else (x*x-t*t)/(2*x))
            return cos(omega*t)*base**degree
        return 2*quad(integrand,0,x)[0]
    h = .003
    m2,m,c,p,p2 = [value(b+j*h) for j in range(-2,3)]
    deriv = (m2-8*m+8*p-p2)/(12*h)
    second = (-m2+16*m-30*c+16*p-p2)/(12*h*h)
    assert second == pytest.approx(c*(degree*(degree+1)/S**2-omega**2),abs=2.e-7)
    actual = 2*quad(lambda t:boundary.radial(t,b,rate,degree)[1]*cos(omega*t),0,b)[0]
    assert actual == pytest.approx(deriv,abs=2.e-8)
    W,R,V = boundary.stencil(2,rate,degree)
    assert sum(V)==pytest.approx(0.,abs=1.e-12)
    assert V@np.arange(len(V))==pytest.approx(sum(W))
    assert sum(W)==pytest.approx(2*quad(lambda t:boundary.radial(t,b,rate,degree)[0],0,b)[0])
    assert sum(R)==pytest.approx(2*quad(lambda t:boundary.radial(t,b,rate,degree)[1],0,b)[0])


def test_nonoverlap_and_trace_variance():
    d = memory_range.larger()['L2-6093']
    K = boundary.CURVATURE['hand']
    W,R,V = boundary.stencil(2,K,1)
    cov,y,starts = boundary.sample(d,1,K)
    assert min(np.diff(starts))>=len(V)
    assert starts[-1]+len(V)<=len(d['close'])
    a = boundary.geometry(2,K)[1]['physical']
    w = np.r_[R-a*W,-V*d['k'][0]*np.sqrt(d['alpha'][0])/3]
    t = np.array([-a,1.,-1.])
    assert t@cov@t == pytest.approx(3*(w@w))
    manual = [(R-a*W)@d['close'][j:j+len(W),:3]-W@np.diff(d['loop'][j:j+len(V),:3],axis=0)
              for j in starts]
    assert np.allclose(np.ravel(manual),y@t)


def test_retarded_angular_and_covariance():
    d = memory_range.larger()['L2-7093']
    for rate in [0.,boundary.CURVATURE['hand']]:
        a = boundary.geometry(2,0.)[0]
        for degree in (1,2):
            taps = shell_wave.traces(2,degree,rate,.5)
            for j,tap in enumerate(taps):
                t = j+.5
                mu = 1-((cosh(rate*t)-1)/(rate*a)**2 if rate else .5*(t/a)**2)
                assert tap==pytest.approx(eval_legendre(degree,mu) if mu>=-1 else 0.)
    n = len(d['close'])
    H = shell_wave.sweep(n,taps)
    x = d['j'][:,3:]-d['loop'][:,3:]
    direct = np.column_stack([np.convolve(z,taps)[:n] for z in x.T])
    assert np.allclose(direct,H@x)
    r = shell_wave.sample(d,2,taps,first=0)
    z = d['close'][:-1,3:]-direct[:-1]
    V = 3*np.eye(n-1)+d['alpha'][3]*d['k'][3]**2/3*(H[:-1]@H[:-1].T)
    assert np.sum(z*np.linalg.solve(V,z)) == pytest.approx(r['chi2'])


def test_actual_filter_never_exceeds_bound():
    d = memory_range.larger()['L2-7093']
    m = 19
    row = memory_range.terms(d,m)
    g = np.pad(d['opening'][1:,:3],((2,2),(0,0)),mode='symmetric')
    w = np.array([np.mean(g[i:i+5],axis=0) for i in range(m+1,len(g)-4)])
    assert np.sum(w*d['close'][m+1:-1,:3])==pytest.approx(row['projection'])
    X = d['j'][:,:3]-d['loop'][:,:3]
    for scalar in [True,False]:
        peak,noise = memory_range.upper_bound(row['B'],row['E'],scalar)
        adj = np.zeros_like(X)
        for j,B in enumerate(row['B']):
            u,_,vh = np.linalg.svd(B)
            A = np.sign(np.trace(B))*np.eye(3) if scalar else u@vh
            adj[m+1-j:len(X)-1-j] += w@A.T
        assert np.all(adj[:2]==0.)
        assert np.sum(X*adj)==pytest.approx(peak)
        assert np.sum(adj**2)*d['alpha'][0]*d['k'][0]**2/3 <= noise+1.e-9
    k = d['k']
    assert np.all(np.diff([memory_range.span(k,t) for t in np.linspace(.02,2/3,100)])<0)


def test_wave_reports():
    for name,reader in [('boundary',boundary),('shell_wave',shell_wave),('memory_range',memory_range)]:
        compare(reader.report(),saved(name))
