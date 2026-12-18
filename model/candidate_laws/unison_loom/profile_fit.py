"""What relative travel laws predict the measured rise of the angular response?"""
from dataclasses import dataclass
import json
import numpy as np
from scipy.optimize import isotonic_regression

from .profile_readings import HERE, WINDOW, KEYS


@dataclass
class Panel:
    mu: np.ndarray
    y: np.ndarray
    raw: np.ndarray
    cov: np.ndarray
    cos: np.ndarray
    hops: np.ndarray
    count: np.ndarray

    def error(self,w):
        return np.sqrt(np.einsum('ij,ijk,ik',w,self.cov,w))

    def test(self,w):
        scale = self.error(w)
        if not scale>0:
            raise ValueError('zero contrast')
        return dict(z=float((w*self.y).sum()/scale),predicted=float((w*self.mu).sum()/scale),
                    raw=float((w*self.raw).sum()/scale))


def panels(keys=KEYS[4:],all_remote=False):
    files = json.loads((HERE/'profile_readings.json').read_bytes())
    parts = [files[k] for k in keys]
    cos,hops,num = (np.array(parts[0][k]) for k in ['cos','hops','count'])
    for d in parts:
        if d['writes']!=WINDOW or any(d[k]!=parts[0][k] for k in ['cos','hops','count']):
            raise ValueError('layout mismatch')
    five = (np.abs(5*cos*cos-1)<1.e-8)|(np.abs(cos)==1)
    used = (hops>=2)&(all_remote|~five)
    avg = lambda k: np.mean([d[k] for d in parts],axis=0)
    v = np.zeros((WINDOW,len(cos),len(cos)))
    a,b = np.triu_indices(len(cos))
    v[:,a,b] = v[:,b,a] = avg('covariance')/len(parts)
    return Panel(*(avg(k)[:,used] for k in ['guide','centred','raw']),v[:,used][:,:,used],
                 cos[used],hops[used],len(parts)*num[used])


def distance(p,kind):
    if kind=='arc':
        return np.arccos(p.cos)/np.pi
    if kind=='hop':
        return p.hops/12.
    if kind=='common':
        return p.cos*0
    r = float(kind)
    return (1-p.cos)/(np.sqrt((1-r)**2+2*r*(1-p.cos))+1-r)


def clock(g):
    t = np.arange(WINDOW)-22.
    return -np.expm1(-g*t)/g if g else t


def fit(coords,weight,observation):
    """Pool equal coordinates before fitting a free nondecreasing curve."""
    unique,idx = np.unique(coords.ravel(),return_inverse=True)
    idx = idx.ravel()
    w = np.broadcast_to(weight,coords.shape).ravel()
    b = np.bincount(idx,weights=w)
    means = np.bincount(idx,weights=w*observation.ravel())/b
    f = isotonic_regression(means,weights=b).x
    return f[idx].reshape(coords.shape)


def loss(p,residual):
    return float(np.sum(residual**2*p.count))


def train(p,kind,g,guide=False):
    y = p.mu if guide else p.y
    t,d = clock(g)[:,None],distance(p,kind)
    def score(s):
        pred = fit(t-s*d,p.count,y)
        return loss(p,pred-y),s,pred
    if kind=='common':
        return score(0.)
    search = [score(s) for s in np.arange(0,101,1.)]
    _,centre,_ = min(search,key=lambda x:x[0])
    search.extend(score(s/20) for s in range(max(0,int(centre*20)-20),int(centre*20)+21))
    return min(search,key=lambda x:x[0])


def compare(p,first,second):
    """Gain over second, and conditional standard deviation. Fits external to p."""
    w = 2*(first-second)*p.count
    return dict(gain=loss(p,second-p.y)-loss(p,first-p.y),
                se=float(p.error(w)),guide=loss(p,second-p.mu)-loss(p,first-p.mu))


def book(all_remote=False):
    a = panels(KEYS[4:6],all_remote)
    b = panels(KEYS[6:],all_remote)
    kinds = ['common','hop','arc',0.,.25,.5,.75,1.]
    rates = [-.03,-.02,-.01,0.,.01,.02,.03,.04]
    base = train(a,'arc',0.)[2]
    null = train(a,'common',0.)[2]
    out = {}
    for kind in kinds:
        seq = []
        for g in rates if kind!='common' else [0.]:
            err,s,pred = train(a,kind,g)
            seq.append(dict(g=g,s=s,training=err,hold=loss(b,pred-b.y),
                            arc=compare(b,pred,base),common=compare(b,pred,null)))
        out[str(kind)] = dict(cases=seq,selected=int(np.argmin([x['training'] for x in seq])))
    return out


if __name__=='__main__':
    doc = {'six':book(),'remote':book(True)}
    (HERE/'profile_fit.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for group,d in doc.items():
        for k,item in d.items():
            j = item['selected']
            v = item['cases'][j]
            flat = next(x for x in item['cases'] if x['g']==0)
            print(group,k,'flat',flat['s'],np.round([flat['arc']['gain'],flat['arc']['se']],2),'fit',v['g'],v['s'],np.round([v['arc']['gain'],v['arc']['se'],v['hold']],2))
