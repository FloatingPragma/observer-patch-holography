"""Two fast replies. Static and expanding flight controls for the local seal signs."""
import json

import numpy as np

from . import exchange as ex, load_signal, seal_clock as sc, seal_profile as sp


def segment(key, launch, write, closed, reverse):
    v = load_signal.Visits(key,reverse)
    selections = json.loads((sc.HERE/'answers.json').read_bytes())['records'][key]['chosen']
    if not any(r['moves'][0]==launch for r in selections):
        raise ValueError('not a verified launch')
    r = next(x for x in v.scan()[1] if x['launch']==launch)
    ids = [i for i,(w,e) in enumerate(r['moves']) if w==write]
    path = r['path'][ids[0]:ids[-1]+2]
    seams = [r['moves'][i][1] for i in ids]
    vis = [v.edge.index(e) for e in seams]
    if vis!=sorted(vis) or (path[0]==path[-1])!=closed:
        raise ValueError('unexpected crossings')
    # For a closed path read the last incoming pair BEFORE its allocation.
    # For an open path read the load on receipt AFTER the last allocation.
    gates = vis[:-1] if closed else vis
    outcomes = []
    for mask in range(1<<len(gates)):
        z = v.ends[write-2].copy()
        for n in range(vis[-1]+int(not closed)):
            u,w = v.pair[n]
            x = z[u]+z[w]
            flip = n in gates and (mask>>gates.index(n))&1
            win = v.raw[(write-1)*v.M+n][-1]
            z[u] = (x+(win ^ int(flip)))//2
            z[w] = x-z[u]
        if closed and z[path[-1]]!=1:
            raise ValueError('changed own reading')
        outcomes.append(int(z[path[-2] if closed else path[-1]]))
    if outcomes!=[1+r['kind']]+[1]*(len(outcomes)-1):
        raise ValueError('not a conjunction')
    return dict(key=key, launch=launch, write=write, path=path, seams=seams,
                crossings=len(vis), options=outcomes)


def moving(r):
    d = ex.travel.prep(r['key'])[-1]
    ids = np.flatnonzero((d['write']==r['write']) & np.isin(d['origin'],r['path']))
    g = d[ids]
    keep = ex.guaranteed(g)[:,1]
    if g['origin'].tolist()!=[0,32,48,64,16] or g['end'].tolist()!=[0,16,32,48,64]:
        raise ValueError('wrong cycle')
    alias = float((2*np.angle(g['cross'][0])/sc.THETA-1)%12)
    p = sc.cf.plus(g,g['age']*sc.THETA)
    q = sc.cf.plus(g[:1],alias*sc.THETA)
    if not (0<alias<1 and abs(p[0]-q[0])<1.e-12 and keep[1:].all()):
        raise ValueError('wrong clock prediction')
    return dict(shorter=alias, signs=[dict(index=int(i),origin=int(a['origin']),
                end=int(a['end']),age=int(a['age']), plus=bool(a['plus']),
                probability=float(b), excludes_shorter=bool(c))
                for i,a,b,c in zip(ids,g,p,keep,strict=True)])


def independent(groups, limits, grid=512, sub=16):
    """Allow an arbitrary baseline and two separate bounded intervals per history."""
    ref = float(sum(sc.likelihood(d,(d['age']+d['delay'])*sc.THETA) for d in groups))
    ok,step,scores = sp.preliminary(groups,ref)
    ids = (sub*ok[:,None]+np.arange(sub)-(sub-1)/2).ravel()
    h = step/sub
    x = ids*h
    if x.min()<h/2 or x.max()+h/2>sp.TAU:
        raise ValueError('inspect active wrap')
    end = np.floor((x+h/2)*np.asarray(limits)[:,None]*grid/sp.TAU+.5).astype(int)
    total = np.zeros_like(end,dtype=float)
    for d in groups:
        mats = []
        for delay in [22,23,24]:
            g = d[d['delay']==delay]
            mats.append(sp.surface(g,g['age'],x,h,grid,1+abs(delay-23)))
        l,m,r = mats
        # Keep the sign of the shift. Relax the two increments independently.
        left,right = l.copy(),r.copy()
        for b in range(int(end.max())+1):
            if b:
                np.maximum(left,np.roll(l,b,axis=1),out=left)
                np.maximum(right,np.roll(r,-b,axis=1),out=right)
            total += (end==b)*(left+m+right).max(axis=1)
    return dict(reference=ref, tested=len(x), grid=grid,
                first_gap=ref-float(scores[scores<ref-sp.LOG20].max()),
                limits=limits,fine=(ref-total.max(axis=1)).tolist())


def collect():
    cases = [('L2-8093',[40,1],40,True), ('L2-6093',[153,442],156,False)]
    early,late = [segment(*c,False) for c in cases]
    if [early,late]!=[segment(*c,True) for c in cases]:
        raise ValueError('service order dependence')
    groups = [sc.read(k) for k in sc.KEYS[5:]]
    return dict(early=early, late=late, moving=moving(early),
                expansion=independent(groups,[0.,1/late['crossings'],.2,.25,1/3,.5]))


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
