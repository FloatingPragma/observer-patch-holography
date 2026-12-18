"""Competing kinematic charts for the tested distances, clock readings and event order."""
import json
from math import sqrt

import numpy as np

from ..chime import sphere
from . import clock_fit,reader,return_clock,rim_range as rr
from .latency import packet
from .remote_trips import HERE,KEYS

EDGE = 0.0735


def colour(near,groups):
    # Saturation ordering. Require all groups and fix the first home at the centre.
    n = len(near)
    labels = [-1]*n
    labels[0] = 0
    def extend(left):
        if not left:
            return len(set(labels))==groups
        seen = {i:{labels[j] for j in near[i] if labels[j]>=0} for i in left}
        i = min(left,key=lambda j:(-len(seen[j]),j))
        for c in sorted(set(range(groups))-seen[i],key=lambda h:(labels.count(h),h)):
            labels[i] = c
            if extend(left-{i}):
                return True
            labels[i] = -1
        return False
    if not extend(set(range(1,n))):
        raise ValueError('no colouring')
    return np.array(labels)


def points(labels,dim):
    basis = np.linalg.cholesky((np.eye(dim)+1)/2)
    template = np.vstack([np.zeros(dim),basis])
    x = EDGE*template[labels]
    x[:,0] += 0.0001*np.arange(len(labels))/len(labels)
    return x


def geometry(info,dim,four=False):
    near = [list(r) for r in info['neighbors']]
    if four:
        for a,_,_,b in rr.gate.rows(info['partners']):
            near[a].append(b)
            near[b].append(a)
    labels = colour(near,dim+1)
    x = points(labels,dim)
    q = np.sqrt(1-np.sum(x*x,axis=1))
    spatial = np.column_stack((x,q))
    inner = spatial@spatial.T
    sin = np.sqrt(np.maximum(0,1-inner**2))
    optical = np.arccosh(np.maximum(1,(1-x@x.T)/np.outer(q,q)))
    chord = np.linalg.norm(x[:,None,:]-x[None,:,:],axis=2)
    # Extra edges in the second panel also separate the two outside homes.
    pairs = {(a,b) for a,row in enumerate(near) for b in row if b>a}
    ids = tuple(np.array(sorted(pairs)).T)
    if np.any(labels[ids[0]]==labels[ids[1]]) or np.min(sin[ids])<1/sqrt(rr.BITS):
        raise ValueError('small separation')
    if not np.all(chord[np.triu_indices(len(labels),1)]>0):
        raise ValueError('coincident records')
    layers = len(reader.layout(info).visits)
    relays = sphere._flood(info['neighbors'])['latest_seal_version']
    rounds = layers+relays+2
    return q,dict(colours=labels.tolist(),layers=layers,relays=relays,rounds=rounds,
                  static_min=float(sin[ids].min()),flat_min=float(chord[ids].min()),
                  optical_max=float(optical.max()),flat_max=float(chord.max()),
                  minimum_rate=float(q.min()),minimum_period=rounds*float(optical.max()))


def scores(data,q,theta):
    p = clock_fit.plus(data,theta*data['age'])
    h = clock_fit.plus(data,theta*data['age']*q[data['origin']])
    actual = np.where(data['plus'],np.log(h/p),np.log((1-h)/(1-p)))
    expected = p*np.log(p/h)+(1-p)*np.log((1-p)/(1-h))
    return dict(n=len(p),static_over_flat=float(actual.sum()),KL_flat=float(expected.sum()),
                max_probability_change=float(np.max(abs(p-h),initial=0)))


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    gamma = theta/rr.FACTOR
    result = {}
    for key in KEYS:
        info,*_ = packet(key)
        d = return_clock.read(key,theta)[0]
        result[key] = {}
        for dim,four in [(2,False),(3,False),(2,True),(3,True)]:
            q,r = geometry(info,dim,four)
            result[key][str(dim)+('_all' if four else '')] = dict(**r,margin=gamma-r['minimum_period'],all=scores(d,q,theta),
                                          fixed=scores(d[(d['write']==1)|d['stay']],q,theta))
    return dict(gamma=gamma,edge=EDGE,runs=result)


if __name__=='__main__':
    doc = run()
    (HERE/'rim_static.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,v in doc['runs'].items():
        for dim,r in v.items():
            if not dim.endswith('all'):
                continue
            print(k,dim,r['margin'],r['static_min'],r['all'])
