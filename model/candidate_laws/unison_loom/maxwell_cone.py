"""Retarded fields in the past of the observer at the selected active write."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import maxwell_sky as mx
from .maxwell_windows import PERIOD, RATES, WIDTH, optical
from .law import HERE


def segments(t,gamma,early=False):
    edges = optical(np.arange(t+1),gamma)
    a = edges[:-1]+.375*np.diff(edges)
    b = edges[:-1]+(.5 if early else .625)*np.diff(edges)
    lo,hi = optical(np.arange(t)+.25,gamma),optical(np.arange(t)+.75,gamma)
    if (np.any(lo-2*WIDTH<edges[:-1]) or np.any(lo+2*WIDTH>a)
            or np.any(hi-2*WIDTH<b) or np.any(hi+2*WIDTH>edges[1:])):
        raise ValueError('aperture crosses a ramp')
    return edges,a,b


def moments(t,gamma,r,early=False):
    """Integrate P_l(mu) times each profile at T_t-r-r*mu. No future values."""
    edges,a,b = segments(t,gamma,early)
    end = edges[-1]
    if r<0 or 2*r>end:
        raise ValueError('outside past cone')
    if r==0:
        M = np.zeros((4,t))
        M[0,-1] = 1
        return M
    # A sum of ramps multiplies successive differences of the coefficients.
    l,h = np.clip((end-r-np.stack((b,a)))/r,-1,1)
    x,w = np.polynomial.legendre.leggauss(3)
    def integrate(lo,hi,ramp):
        u = (lo+hi)/2 + x[:,None]*(hi-lo)/2
        y = (end-r-r*u-a)/(b-a) if ramp else 1.
        P = np.polynomial.legendre.legvander(u,3)
        return np.einsum('kti,kt->it',P,w[:,None]*(hi-lo)*y/4)
    F = integrate(-1,l,False)+integrate(l,h,True)
    F[:,:-1] -= F[:,1:]
    return F


def fields(m,d):
    """Integrate the azimuth exactly. m has shape (...,4,16), d is a unit vector."""
    def electric(p,q,r,s):
        a = np.einsum('...tk,kij,j->...ti',q,mx.A,d)
        b = np.einsum('...k,kij,j->...i',s[...,2,:],mx.A,d)
        p2,a3 = p[...,2,:],a[...,3,:]
        def radial(v):
            return d*(v@d)[...,None]
        return (np.sqrt(1.5)*((2*p[...,0,:]+p2)/3-radial(p2)+np.cross(d,r[...,1,:]))
                +np.sqrt(2/3)*((3*a[...,1,:]+2*a3)/5-radial(a3)+np.cross(d,b)))
    p,q,r,s = np.split(m,[3,8,11],axis=-1)
    return np.concatenate((electric(p,q,r,s),electric(-r,-s,p,q)),axis=-1)


def point(d,t,gamma,r,axis,early=False):
    M = moments(t,gamma,r,early)
    # Rows map the individually withheld closing coefficients to the six outputs.
    L = fields(M.T[:,None,:,None]*np.eye(16)[None,:,None,:],axis)
    at = optical(t,gamma)-r
    L *= (1-gamma*at/PERIOD)**2
    accum = np.cumsum(L[::-1],axis=0)[::-1]
    V = np.einsum('tki,tkj->ij',L,L)/mx.balance.S
    V += np.einsum('tki,tkj,k->ij',accum,accum,d.var)
    def response(y):
        return np.einsum('tki,tk->i',L,y[:t])
    obs,pred = response(d.closing),response(d.forecast)
    diff = obs-pred
    return dict(radius=float(r),observed=obs.tolist(),predicted=pred.tolist(),
                sd=np.sqrt(V.diagonal()).tolist(),cov=V.tolist(),
                test=mx.statistic(diff@np.linalg.solve(V,diff),6))


def catalogue():
    out = {}
    for key in mx.KEYS:
        data = mx.read(key)
        t = len(data.closing)
        rows = {}
        for name,g in RATES.items():
            end = optical(t,g)
            r = (end-optical(t-1,g))/4
            rows[name] = dict(limit=end/2,half=point(data,t,g,end/4,data.n[0]),
                              near=point(data,t,g,r,data.n[0]),
                              early=point(data,t,g,r,data.n[0],True))
        out[key] = dict(axis=data.n[0].tolist(),charts=rows)
    return out


def render():
    meta = json.loads((HERE/'manifest.json').read_bytes())
    readings = {}
    for key in mx.KEYS:
        data = mx.read(key)
        readings[key] = dict(delivery=[[r['receiver'],r['last_receipt'],r['seal']]
                                        for r in meta[key]['receipts']],
                             measured=data.closing.tolist(),predicted=data.forecast.tolist(),
                             var=data.var.tolist())
    payload = json.dumps(dict(period=PERIOD,rates=RATES,readings=readings,A=mx.A.tolist()),
                         separators=(',',':'),allow_nan=False)
    return (HERE/'maxwell_template.html').read_text().replace('/* RECORDS */null',payload)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path,nargs='?')
    path = cli.parse_args().output
    if path:
        path.write_text(render())
    else:
        (HERE/'maxwell_cone.json').write_text(json.dumps(catalogue(),indent=2,allow_nan=False)+'\n')
