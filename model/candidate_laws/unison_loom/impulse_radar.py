"""A change of local radar acceleration invisible to the specified timing comparisons."""
from math import isqrt
import json
import numpy as np

from .impulse_phase import sites,chart
from .phase_records import HERE,group


def clearance(d):
    p = sites(d)
    U = chart.U
    if U!=10**6:
        raise ValueError('changed unit')
    r = np.array([isqrt(int(x)) for x in ((p[:,:3]-p[0,:3])**2).sum(1)])
    a,b,k = chart.ev.edges(d)['hands'].T
    t = p[a,3]
    u = p[b,3]+k*U
    mid = U//2
    keep = (t<=mid)&(mid<=u)
    if np.any((t==mid)|(u==mid)) or keep.sum()!=320:
        raise ValueError('ambiguous strand')
    # At the midpoint of the period, use the endpoint in the SAME
    # straight half-leg. The direction of the bend drops out.
    dt = np.minimum(mid-t,u-mid)
    end = np.where(mid-t<=u-mid,a,b)
    gap = (abs(25*r[end]-24*dt)//25-1)[keep]
    if min(r[1:])<=5000 or min(gap)-9600<=5000:
        raise ValueError('an existing clock may see the change')
    return dict(sites=int(min(r[1:])),hands=int(min(gap)),throughout=int(min(gap)-9600),
                strands=int(keep.sum()))


def range_check():
    # Integrate the optical-coordinate geodesic instead of the analytical
    # radar acceleration. Use long precision to resolve the small difference.
    from decimal import Decimal as D,localcontext
    with localcontext() as ctx:
        ctx.prec = 55
        q = D('.999')
        H = -q.ln()
        k = 1-q
        def eta(t):
            return (1-(-H*t).exp())/k
        def time(x):
            return -(1-k*x).ln()/H
        radius = D('.001')
        start = time(D('.5'))
        duration = D('.0005')
        # T +/- R are the receiver's own return and send times.
        lo,hi = eta(start-radius),eta(start+radius)
        x0,r0 = (hi+lo)/2,(hi-lo)/2
        v0 = -k*r0/(1-k*x0)
        def solve(changed,N):
            def f(x,r,v):
                g = k/(1-k*x)
                w = g*r
                fx,fr = g,D(0)
                if changed:
                    # log Omega = -log(1-(g r)^2) on the inner cylinder.
                    fx += 2*g*w*w/(1-w*w)
                    fr += 2*g*w/(1-w*w)
                return v,-(1-v*v)*(v*fx+fr)
            def integrate(stop):
                x,r,v = x0,r0,v0
                h = (stop-x)/N
                for _ in range(N):
                    a,b = f(x,r,v)
                    c,d = f(x+h/2,r+h*a/2,v+h*b/2)
                    e,l = f(x+h/2,r+h*c/2,v+h*d/2)
                    m,n = f(x+h,r+h*e,v+h*l)
                    r,v = r+h*(a+2*c+2*e+m)/6,v+h*(b+2*d+2*l+n)/6
                    x += h
                return (time(x+r)+time(x-r))/2,(time(x+r)-time(x-r))/2
            x = x0+duration
            for _ in range(10):
                t,R = integrate(x)
                x += start+duration-t
            if abs(t-start-duration)>D('1e-32'):
                raise ArithmeticError('wrong radar time')
            return R-radius
        out = {}
        for label,flag,sign in [('background',False,1),('changed',True,-1)]:
            a,b = solve(flag,8),solve(flag,24)
            if not D('1.23e-16')<sign*b<D('1.27e-16') or abs(a-b)>D('1e-29'):
                raise ArithmeticError('unexpected range change')
            out[label] = float(b)
        return out


def run():
    return dict(clearance={d.key:clearance(d) for d in group(2)},changes=range_check())


if __name__=='__main__':
    doc = run()
    (HERE/'impulse_radar.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print(doc)
