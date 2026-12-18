"""Comoving flight with a common detector response in local proper time."""
import json
import numpy as np
from itertools import combinations

from .profile_clock import HERE, KEYS, RATES, menu, electric, panels, weights
from .profile_fit import distance, fit, loss, compare
from scipy.special import ndtr


def ratio(x,i,j):
    return (x[-1]-x[i])/(x[-1]-x[j])


def select(mean,variance,chord):
    i,j = np.array(list(combinations(range(len(chord)-1),2))).T
    a,b,k = menu(len(mean))
    def sums(x):
        z = np.vstack([np.zeros(x.shape[1]),x.cumsum(axis=0)])
        return z[b+1]-z[a],z[b+k+1]-z[a+k]
    left,right = sums(variance)
    early,late = sums(mean)
    z = (early[:,i]-late[:,j])/np.sqrt(left[:,i]+right[:,j])
    lower = np.log(ratio(chord,i,j))/k[:,None]
    out = {}
    for g in RATES:
        score = np.where(lower<g-1.e-10,z,-np.inf)
        if not np.isfinite(score.max()):
            continue
        t,r = np.unravel_index(int(score.argmax()),score.shape)
        out[str(g)] = dict(bands=[int(i[r]),int(j[r])],early=[int(a[t]+1),int(b[t]+1),int(k[t])],
                           limit=float(lower[t,r]))
    return out


def assess(p,cases):
    w = np.zeros_like(p.y)
    w[:6,-1] = -1/6
    w[-6:,-1] = 1/6
    def read(u):
        return dict(**p.test(u),delta=float((u*p.y).sum()),se=float(p.error(u)))
    far = read(w)
    out = {}
    for g,case in cases.items():
        u = weights(p,case,'early')
        record = read(u)
        record['tail10'] = min(1.,len(RATES)*float(ndtr(-min(far['z'],record['z']))))
        for delta in [.1,.2]:
            record[str(delta)] = p.test(weights(p,case,'early',delta))['z']
        out[g] = record
    return dict(far=far,results=out)


def flight(d,g,span):
    if g==0:
        return span*d
    return -np.log1p(np.expm1(-g*span)*d)/g


def predict(a,kind,g):
    d = distance(a,kind)
    t = np.arange(len(a.y))[:,None]
    def at(s):
        x = t-flight(d,g,s)
        model = fit(x,a.count,a.y)
        return loss(a,model-a.y),s,model
    _,best,_ = min((at(s) for s in range(101)),key=lambda x:x[0])
    error,s,pred = min((at(h/20) for h in range(max(0,best*20-20),best*20+21)),key=lambda x:x[0])
    return error,s,pred


def predictions():
    out = {}
    for label,make in [('loop',panels),('electric',electric)]:
        train,test = make(KEYS[4:6]),make(KEYS[6:])
        screen = predict(train,'arc',0)[2]
        common = predict(train,'common',0)[2]
        flipped = screen[:,::-1]
        def report(p):
            return dict(hold=loss(test,p-test.y),screen=compare(test,p,screen),
                        common=compare(test,p,common),reverse=compare(test,p,flipped))
        data = {}
        for k in ['arc','hop',0.,.25,.5,.75,1.]:
            rows = []
            for g in [-.02,-.01,0.,.01,.02,.04,.1,.2]:
                err,s,p = predict(train,k,g)
                rows.append(dict(g=g,span=s,training=err,**report(p)))
            data[str(k)] = dict(cases=rows,selected=int(np.argmin([r['training'] for r in rows])))
        out[label] = data
    return out


def run():
    out = {}
    for name,read in [('loop',panels),('electric',electric)]:
        p = read()
        choices = select(p.mu,p.cov.diagonal(axis1=1,axis2=2),distance(p,1.))
        data = dict(choices=choices,measured=assess(p,choices))
        if name=='electric':
            for alt in ['closing','opening','noise']:
                data[alt] = assess(electric(channel=alt),choices)
        for k in KEYS[4:]:
            data[k] = assess(read([k]),choices)
            data['omit_'+k] = assess(read([a for a in KEYS[4:] if a!=k]),choices)
        out[name] = data
    out['predictions'] = predictions()
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'profile_proper.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for meter in ['loop','electric']:
        print(meter,doc[meter]['measured']['far'])
        for g,c in doc[meter]['choices'].items():
            t = doc[meter]['measured']['results'][g]
            print(meter,g,c['bands'],c['early'],np.round([c['limit'],t['z'],t['raw'],t['0.1']],3),'%.2g'%t['tail10'])
