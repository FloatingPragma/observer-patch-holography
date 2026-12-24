"""Order fractions in constant curvature diamonds and forecasts for the Loom counts."""
from functools import lru_cache
import json
from math import pi,log
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from .law import HERE


@lru_cache(None)
def rule(n):
    nodes,weights = roots_legendre(n)
    # Suppress endpoint square roots in the chain integral.
    a = (nodes+1)*(pi/4)
    return np.sin(a)**2, (pi/4)*np.sin(2*a)*weights


def volume(t,d,K):
    if d not in (3,4) or K not in (-1,0,1) or np.any(np.asarray(t)<0):
        raise ValueError('outside the comparison')
    if K==-1 and np.any(np.asarray(t)>=pi):
        raise ValueError('past the convex interval')
    x = np.asarray(t)*.5
    if not K:
        return (pi/12 if d==3 else pi/24)*np.asarray(t,dtype=float)**d
    if K==1:
        tan,lc = np.tanh(x),np.log(np.cosh(x))
    else:
        tan,lc = np.tan(x),np.log(np.cos(x))
    value = K*(x-tan) if d==3 else lc-K*tan**2/2
    # Direct radial integration avoids cancellation in a small diamond.
    if np.any(x<.03):
        z,w = rule(12)
        h = x[...,None]*z
        v = x*((np.tanh(h) if K==1 else np.tan(h))**(d-1)@w)
        value = np.where(x<.03,v,value)
    return (2*pi if d==3 else 8*pi/3)*value


def kernel(t,d,K,n):
    # Integrate by the proper separation u from the first tip.
    z,w = rule(n)
    t = np.asarray(t)[...,None]
    u = t*z
    s = {0:lambda y:y, 1:np.sinh,-1:np.sin}[K]
    e = 2*s((t-u)*.5)**2/(s(t)*s(u))
    if d==3:
        f = e
    else:
        y = np.sqrt(e*(e+2))
        f = (1+e)*y-np.arcsinh(y)
        small = e<.001
        b = e[small]
        f[small] = (4*np.sqrt(2)/3)*b**1.5*(1+3*b/20-3*b*b/224+b**3/384)
    return u,2*pi*s(u)**(d-1)*f*(t*w)


def fractions(t,d,K,n=96):
    vol = volume(t,d,K)
    u,w = kernel(t,d,K,n)
    v,r = kernel(u,d,K,n)
    if abs(w.sum()/vol-1)>1.e-7:
        raise ArithmeticError('volume normalization')
    pairs = float(2*(volume(u,d,K)@w)/vol**2)
    triples = float(6*(((volume(v,d,K)*r).sum(axis=-1))@w)/vol**3)
    fork = float(6*(volume(u,d,K)**2@w)/vol**3)
    return [float(vol),pairs,triples,3*pairs-2*fork+triples]


def fit(ratio,d):
    # Solve using the first doubling only. The last endpoint must be in the chart.
    K = 1 if ratio<2**d else -1
    if abs(ratio-2**d)<1.e-7:
        return 0,0.
    def test(x):
        return volume(2*x,d,K)/volume(x,d,K)-ratio
    if ratio<=2 or (K==-1 and test(pi/4)<=0):
        return None
    return K,brentq(test,.00001,100. if K==1 else pi/4)/8


def predict(values,d,K,step):
    points = [fractions(h*step if K else h,d,K) for h in (8,16,32)]
    scale = values[0][0]/points[0][0]
    return dict(d=d,K=K,step=step,
                forecasts=[[scale*v,a,b,c] for v,a,b,c in points])


def run():
    doc = json.loads((HERE/'diamonds.json').read_bytes())
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    gamma = 2*pi*theta/log(3)
    result = {}
    for k,r in doc.items():
        if not k.startswith('L2'):
            continue
        cases = {}
        for label,rows in r.items():
            if label=='T' or '32' not in rows:
                continue
            values = [[rows[str(t)]['summary'][p]['mean'] for p in ('events','pairs','triples','one')]
                      for t in [8,16,32]]
            ratio = values[1][0]/values[0][0]
            forecasts = {}
            for d in [3,4]:
                forecasts['flat'+str(d)] = predict(values,d,0,0.)
                forecasts['direct'+str(d)] = predict(values,d,1,gamma)
                pair = fit(ratio,d)
                forecasts['fit'+str(d)] = None if pair is None else predict(values,d,*pair)
            cases[label] = dict(observed=values,ratio=ratio,models=forecasts)
        result[k] = cases
    return result


if __name__=='__main__':
    data = run()
    (HERE/'diamond_geometry.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for k,r in data['L2-6093'].items():
        print(k)
        for label,model in r['models'].items():
            if model is not None:
                a = np.array(model['forecasts'])
                print(label,round(model['step'],5),np.round(a[:,0]).astype(int),a[:,1].round(4),a[:,2].round(4),a[:,3].round(5))
