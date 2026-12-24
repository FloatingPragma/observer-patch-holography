"""Four first-arrival rows predict other pairs using frozen distance functions."""
import json
from math import pi,log,expm1
import numpy as np

from .diamonds import order
from .diamond_sky import ANCHORS,GAP
from .remote_trips import HERE,KEYS


def recover(rows):
    # Four unit tetrahedral directions. Recover Euclidean or angular
    # coordinates using just the four stations' first arrival lags.
    u = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    lag = rows.T
    D = rows.max(1)
    length = rows[0,ANCHORS[1]]
    r = length*np.sqrt(3/8)
    euclidean = -3/(8*r)*lag.astype(float)**2@u
    estimate = .75*np.cos(pi*lag/D)@u
    norm = np.linalg.norm(estimate,axis=1)
    sphere = estimate/norm[:,None]
    return euclidean,sphere,float(D.max())


def travel(idx,rate):
    return idx if rate==0 else (2*GAP)*(1-np.exp(-rate*idx))/(-expm1(-2*GAP*rate))


def trial(pred,actual,rate,start=0):
    # Count errors for every version gap with this absolute distance scale.
    idx = np.r_[1:2*GAP+1]
    budget = np.exp(-rate*start)*travel(idx,rate)
    first = np.searchsorted(budget,pred-1.e-10)+1
    offset = abs(first-actual)
    return dict(exact=int((offset==0).sum()),within_one=int((offset<=1).sum()),
                clipped_mae=float(offset.mean()),absent=int((first>2*GAP).sum()))


def run():
    _,ds=order(KEYS[0])
    d=ds['parents'].copy()
    np.fill_diagonal(d,0)
    x,u,D=recover(d[ANCHORS])
    other=np.setdiff1d(np.arange(len(d)),ANCHORS)
    i,j=(other[k] for k in np.triu_indices(len(other),1))
    lag=d[i,j]
    def dist(z):
        return np.linalg.norm(z[i]-z[j],axis=1)
    def arc(z):
        return D/pi*np.arccos(np.clip((z[i]*z[j]).sum(axis=1),-1.,1.))
    g=log(11/9)/GAP
    checks={}
    for name,v in [('linear',dist(x)),('plane',dist(x[:,:2])),
                   ('chord',dist(u)*D/pi),('arc',arc(u)),('shift',arc(np.roll(u,160,axis=0)))]:
        checks[name]={t:trial(v,lag,k) for t,k in [('steady',0),('growing',g),('contracting',-g)]}
    # Freeze the geometry before scoring the shifted comparisons.
    a,b=np.triu_indices(len(d),1)
    keep=np.isin(a,ANCHORS)|np.isin(b,ANCHORS)
    a,b=a[keep],b[keep]
    known = D/pi*np.arccos(np.clip((u[a]*u[b]).sum(axis=1),-1.,1.))
    held = arc(u)
    repeat={}
    for tag,rate in [('steady',0),('growing',g),('contracting',-g)]:
        t=d[a,b]
        target=(travel(t,rate)+travel(t-1,rate))/2
        scale=float(known@target/(known@known))
        repeat[tag]=dict(scale=scale,original_late=trial(held,lag,rate,GAP),
                         rescaled=trial(scale*held,lag,rate),
                         rescaled_late=trial(scale*held,lag,rate,GAP))
    return dict(repeat=repeat,known=len(a),n=len(i),radii=d[ANCHORS].max(1).tolist(),diameter=D,checks=checks)


if __name__=='__main__':
    results=run()
    (HERE/'diamond_lags.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    for name,v in results['checks'].items():
        print(name,[(r['exact'],r['within_one'],round(r['clipped_mae'],3),r['absent']) for r in v.values()])
