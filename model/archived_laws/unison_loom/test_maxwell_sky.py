"""Independent angular quadrature, restricted nulls, window and receipt controls."""
import json
from math import comb

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import chi2

from . import maxwell_sky as mx, maxwell_windows as win, maxwell_cone as cone


def test_forecast_excludes_both_meters(monkeypatch):
    key = 'L1-8092'
    d = mx.read(key)
    short = win.calibrated(key)
    info,tape,signs,j,o,c,z,B = mx.packet(key)
    c.fill(-10)
    o.fill(70)
    delta = (tape['lo']-tape['hi'])/2
    tape.update(lo=delta,hi=-delta)
    def changed(_):
        return info,tape,signs,j,o,c,z,B
    monkeypatch.setattr(mx,'packet',changed)
    e = mx.read(key)
    np.testing.assert_array_equal(d.forecast,e.forecast)
    assert np.linalg.norm(e.closing-d.closing)>10
    z.fill(66)
    tape['rate'].fill(-50)
    monkeypatch.setattr(win,'packet',changed)
    np.testing.assert_array_equal(short,win.calibrated(key))
    assert np.linalg.norm(mx.read(key).forecast-d.forecast)>1.


def test_moments_and_missing_direction():
    d = mx.read('L2-7093')
    w = mx.sky(d.n)
    np.testing.assert_allclose(np.einsum('tki,tji->kj',w,w)/12,np.eye(16),atol=2e-12)
    np.testing.assert_allclose(w.transpose(0,2,1)@w,
                               8*(np.eye(3)-d.n[:,:,None]*d.n[:,None,:]),atol=2e-12)
    e = np.einsum('tk,nki->tni',d.closing,w)
    F = np.concatenate([e,np.cross(d.n,e)],axis=2)
    f,g = mx.central(d.closing)
    np.testing.assert_allclose(f,F.mean(axis=1),atol=2e-12)
    np.testing.assert_allclose(g.reshape(len(f),6,3),-F.transpose(0,2,1)@d.n/12,atol=2e-12)
    # Independent inverse, using the traceless symmetric part for l=2.
    recover = -np.einsum('tlij,kij->tlk',g,mx.A)*np.sqrt(6)/3
    back = np.column_stack((f[:,:3]*np.sqrt(1.5),recover[:,0],-f[:,3:]*np.sqrt(1.5),-recover[:,1]))
    np.testing.assert_allclose(back,d.closing,atol=2e-12)
    # All rays in a tilted circle n_z=u allow a missing direction after a boost.
    a = np.arange(31)*.44
    u = .61
    n = np.column_stack((np.sqrt(1-u*u)*np.cos(a),np.sqrt(1-u*u)*np.sin(a),u+0*a))
    y = mx.sky(n)[:,:,2]
    f,g = mx.central(y)
    np.testing.assert_allclose(u*f+g[:,:,:,2].reshape(f.shape),0.,atol=2e-12)
    assert mx.moving(y,None)['minimum']<1.e-23
    assert mx.line(np.outer(a,[1.,2.,0.]))['upper']>.99


def test_translation_variance_and_bound():
    f,g = mx.central(np.eye(16))
    g = g.reshape(16,6,3)
    v = mx.unit(np.array([8.,3.,-7.]))
    for u in [-8.,-.5,0.,.35,1.,2.]:
        a,b,d = 2*u*u/3+4/15, 2*u/3, 2*u*u/3+2/15
        X = u*f+g@v
        np.testing.assert_allclose(np.linalg.eigvalsh(X.T@X),np.repeat(sorted([a+b,a-b,d]),2))
    # Independent convolution for the positive-part bound.
    for r,s in [(6,73.),(16,170.668),(16,482.859)]:
        h = s-8
        k = 2*r
        def cond(x):
            q = max(h-2*x,0.)
            return chi2.pdf(x,k)*(k*chi2.sf(q,k+2)+(2*x-h)*chi2.sf(q,k))
        v1 = quad(cond,0,h/2,epsabs=1.e-45)[0]
        v2 = quad(cond,h/2,np.inf,epsabs=1.e-45)[0]
        assert mx.upper(s,r)==pytest.approx((v1+v2)/8,rel=2.e-8,abs=1.e-40)


def test_window_spectrum():
    # Independent Fourier integration for the dimensionless variance.
    f = lambda x:x**3*np.sinc(x/(2*np.pi))**8
    val = sum(quad(f,i*2*np.pi,(i+1)*2*np.pi)[0] for i in range(150))
    assert abs(win.I-val)<1e-9
    # Difference of two four-box splines has an eight-box density.
    def integrand(x,d):
        h = sum((-1)**i*comb(8,i)*max(x+4-i,0)**7 for i in range(9))/5040
        return 6*h/(d+x)**4
    for d in (11.,12.,24.):
        ref = quad(integrand,-4,4,args=(d,),points=np.arange(-3,4))[0]/val
        assert win.kernel(d)==pytest.approx(ref,rel=1e-9)
    for rate in win.RATES.values():
        R = win.covariance(165,rate)
        b = win.bound(330)
        assert np.abs(R-np.eye(330)).sum(axis=0).max()<b['row']
        assert np.sum((R-np.eye(330))**2)<b['norm2']
    with pytest.raises(ValueError):
        win.kernel(8.)


def test_retarded_continuation():
    d = mx.read('L1-9092')
    y = d.closing
    t = len(y)
    axis = mx.unit(np.array([1.,3.,-6.]))
    x = mx.unit(np.cross(axis,[1.,0.,0.]))
    y_axis = np.cross(axis,x)
    az = np.arange(11)*2*np.pi/11
    ring = np.cos(az)[:,None]*x+np.sin(az)[:,None]*y_axis
    for early in (True,False):
        edges,a,b = cone.segments(t,.0001,early)
        end = edges[-1]
        with pytest.raises(ValueError):
            cone.moments(t,.0001,end,early)
        at = cone.moments(t,.0001,0.,early)@y
        np.testing.assert_allclose(cone.fields(at,axis),mx.central(y)[0][-1],atol=1e-12)
        r = end*.38
        result = cone.fields(cone.moments(t,.0001,r,early)@y,axis)
        # Direct plane-wave sum, splitting the sphere at transition circles.
        cuts = np.unique(np.clip((end-r-np.r_[0,a,b,end])/r,-1,1))
        v,w = np.polynomial.legendre.leggauss(6)
        mu = (cuts[:-1,None]+np.diff(cuts)[:,None]*(1+v)/2).ravel()
        area = (np.diff(cuts)[:,None]*w/4).ravel()
        n = (mu[:,None,None]*axis+np.sqrt(1-mu**2)[:,None,None]*ring).reshape(-1,3)
        delays = end-r-r*(n@axis)
        ramps = np.clip((delays[:,None]-a)/(b-a),0,1)
        moments = ramps@np.diff(y,axis=0,prepend=np.zeros_like(y[:1]))
        e = np.einsum('nk,nki->ni',moments,mx.sky(n))
        check = np.column_stack((e,np.cross(n,e))).reshape(len(mu),len(az),6)
        np.testing.assert_allclose(area@check.mean(axis=1),result,atol=2e-12)


def test_receipt_results():
    doc = mx.run()
    assert doc['both']['template']==dict(lines=8,axes=4)
    assert doc['both']['electric']==dict(lines=7,axes=1)
    assert doc['both']['split']==dict(lines=0,axes=1)
    assert doc['both']['both']['chi2']==pytest.approx(13502.424834,abs=.0001)
    for key,r in doc['histories'].items():
        for name in ('full','transfers'):
            assert (r['moving'][name]['upper']<.05/8)==key.startswith('L2')
        assert (r['moving']['offset']['upper']<.05/8)==(key in ['L2-6093','L2-7093'])
    assert .007<doc['L2']['gradient2']['predict']['upper']<.008
    windows = win.run()
    assert windows['analytic']['tv']<.00811
    assert .00012<windows['geometry']['pinsker']<windows['geometry']['analytic_tv']<.00066
    assert windows['adjacent']['n']==3360
    R,F = (win.covariance(58,g) for g in win.RATES.values())
    D = np.linalg.solve(R,F)
    direct = 8*(np.trace(D)-len(D)-np.linalg.slogdet(D)[1])
    assert direct==pytest.approx(win.distinguish(58),abs=1e-11)
    for tag in win.RATES:
        for setname in ('short','full'):
            result = windows['all'][tag][setname]
            assert result['df']==(4896 if setname=='short' else 13440)
            assert .3<result['upper']<.8
    for name,record in [('sky',doc),('windows',windows),('cone',cone.catalogue())]:
        saved = json.loads((mx.HERE/f'maxwell_{name}.json').read_text())
        def verify(a,b):
            if isinstance(a,dict):
                assert a.keys()==b.keys()
                for k in a:
                    verify(a[k],b[k])
            elif isinstance(a,list) and isinstance(a[0],dict):
                for x,y in zip(a,b,strict=True):
                    verify(x,y)
            else:
                np.testing.assert_allclose(a,b,rtol=2.e-6,atol=2.e-8)
        verify(record,saved)
