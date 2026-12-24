"""Predict two complete angular profiles with one travel law and separate responses."""
import json
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2

from .profile_clock import HERE, KEYS, electric, panels
from .profile_fit import fit


EDGE = np.arccos((3+1/np.sqrt(5))/np.sqrt(10+6/np.sqrt(5)))


def fractions(p,kind,wide=False):
    # One source ring is active at the first opening.
    cos = p.cos
    if wide:
        cos = np.cos(np.maximum(0.,np.arccos(cos)-EDGE))
    if kind=='arc':
        return np.arccos(cos)/np.pi
    if kind=='hop':
        return (p.hops-int(wide))/12.
    if kind=='common':
        return np.zeros_like(p.cos)
    r = float(kind)
    return np.sqrt((1-r)**2+2*r*(1-cos))/(1+r)


def delays(d,g,T):
    """Proper arrival when T is the time to the opposite direction."""
    if not g:
        return d*T
    return -np.log1p(np.expm1(-g*T)*d)/g


def shape(p,arrive):
    age = np.arange(len(p.y))[:,None]-arrive
    selected = age>=0
    denom = np.broadcast_to(p.count,p.y.shape)
    ans = np.zeros_like(p.y)
    if np.any(selected):
        ans[selected] = np.maximum(0,fit(age[selected],denom[selected],p.y[selected]))
    return ans


def weighted(p,y):
    return float(np.sum((p.y-y)**2*p.count))


def calibrate(train,kind,g,wide=False,extra=0):
    d = fractions(train[0],kind,wide)
    def fit_at(T):
        t = delays(d,g,T)-extra
        err = sum(n*weighted(p,shape(p,t)) for n,p in enumerate(train,1))
        return err,float(T)
    err,T = min(fit_at(k) for k in range(101))
    err,T = min(fit_at(k/20) for k in range(max(0,int(20*T)-20),int(20*T)+21))
    return dict(kind=kind,g=g,T=T,training=err,wide=wide,extra=extra)


def predict(train,row):
    t = delays(fractions(train[0],row['kind'],row['wide']),row['g'],row['T'])-row['extra']
    return [shape(p,t) for p in train]


def square(v,y):
    return float((y*np.linalg.solve(v,y[:,:,None])[:,:,0]).sum())


def assessment(test,pred):
    return dict(q=sum(square(p.cov,p.y-x) for p,x in zip(test,pred,strict=True)),
                n=sum(p.y.size for p in test),
                model=sum(square(p.cov,p.mu-x) for p,x in zip(test,pred,strict=True)))


def limit(q,n,alpha):
    """One-sided upper limit on RMS displacement of the held means in whitened units."""
    if chi2.cdf(q,n)<alpha:
        return None
    return float(np.sqrt(brentq(lambda x:ncx2.cdf(q,n,x)-alpha,0,2*(q+n))/n))


def diagnostic(test,pred,k):
    res = assessment(test,pred)
    q,n = res['q'],res['n']
    res.update(upper_tail=float(chi2.sf(q,n)),upper=limit(q,n,.05/k))
    # Contrast against the independent guide at exactly the same resolution.
    z = 0.
    for p,x in zip(test,pred):
        w = np.linalg.solve(p.cov,(p.mu-x)[:,:,None])[:,:,0]
        z += float(np.sum(w*(p.y-x)))
    res['guide_direction'] = z/np.sqrt(res['model']) if res['model']>1.e-16 else None
    return res


def run():
    train = [f(KEYS[4:6]) for f in (panels,electric)]
    held = [f(KEYS[6:]) for f in (panels,electric)]
    choices = {}
    rates = [-.04,-.02,-.01,-.005,0.,.005,.01,.02,.03,.04,.05,.075,.1,.2,3.]
    for g in rates:
        choices[str(g)] = min((calibrate(train,k,g) for k in [1.,.95,.9,.8,.75,.5,.25]),
                              key=lambda x:x['training'])
    best = lambda sign:min((c for c in choices.values() if c['g']*sign>0),key=lambda x:x['training'])
    candidates = {'expanding':best(1),'steady':choices['0.0'],'contracting':best(-1),
                  'arc':calibrate(train,'arc',0.),'hop':calibrate(train,'hop',0.),
                  'common':calibrate(train,'common',0.),'direct':choices['3.0']}
    predictions = {k:predict(train,x) for k,x in candidates.items()}
    predictions['reversed'] = [v[:,::-1] for v in predictions['expanding']]
    predictions['calibration'] = [p.mu for p in held]
    predictions['absent'] = [np.zeros_like(p.mu) for p in held]
    tests = {}
    base = predictions['expanding']
    for name,val in predictions.items():
        row = diagnostic(held,val,len(predictions))
        # The signed difference of two squared distances has known noise.
        norm = sum(square(p.cov,x-y) for p,x,y in zip(held,val,base,strict=True))
        row['gain_over_expansion'] = assessment(held,base)['q']-row['q']
        row['se_gain'] = 2*np.sqrt(norm)
        row['meters'] = [assessment([p],[x]) for p,x in zip(held,val,strict=True)]
        tests[name] = row
    return dict(rates=choices,selected=candidates,tests=tests,
                values={k:[np.round(y,9).tolist() for y in x] for k,x in predictions.items()
                        if k in ('expanding','steady','arc')})


if __name__=='__main__':
    doc = run()
    (HERE/'profile_joint.json').write_text(json.dumps(doc,separators=(',',':'),allow_nan=False)
                                           .replace('],[','],\n[')+'\n')
    for k,x in doc['tests'].items():
        print(k,doc['selected'].get(k,{}),np.round([x['q'],x['n'],x['model'],x['upper_tail'],
              x['upper'] or -1,x['gain_over_expansion'],x['se_gain'],x['guide_direction'] or 0],4))
