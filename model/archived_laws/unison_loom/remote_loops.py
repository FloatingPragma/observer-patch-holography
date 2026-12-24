"""Measure a returning impulse on held loop detectors, with all unrelated transfers fixed."""
from itertools import product
import json
import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import reader, reach
from .latency import packet
from .field_tag import predict
from .remote_trips import END, KEYS, HERE, Visits, exact, pulse


def support(B,rows,T):
    hit = (B!=0).astype(int)
    distance = shortest_path(hit.T@hit>0,directed=False,unweighted=True).astype(int)
    d = np.full(len(distance),len(distance))
    front = np.full(len(d),T+len(d))
    for row in rows:
        for t,e,_ in pulse(row):
            hops = distance[hit[e]!=0].min(axis=0)
            d = np.minimum(d,hops)
            front = np.minimum(front,t+1+hops)
    return d,front


def masks(d,front,returned,T):
    time = np.arange(T)[:,None]
    after = time>=returned
    remote = d>=2
    yield 'after',remote&after
    yield 'one',(d>=1)&after
    yield 'three',(d>=3)&after
    for k in (0,1):
        yield f'parity{k}',remote&after&(np.arange(len(d))%2==k)
    yield 'before',remote&(time<front)
    yield 'first',remote&(time==front)
    yield 'through',remote&~after


def components(truth_pred,rival,raw):
    diff = truth_pred-rival
    return dict(energy=float(reader.S*np.sum(diff**2)),
                response=float(reader.S*np.sum(diff*(raw-rival))))


def fit(parts):
    energy = sum(x['energy'] for x in parts)
    y = sum(x['response'] for x in parts)
    if energy<1.e-12:
        return None
    return dict(gain=y/energy,sd=1/np.sqrt(energy),z=y/np.sqrt(energy),
                log_gain=y-energy/2)


def trial(key,check=True):
    info,tape,_,j,_,_,_,B = packet(key)
    mesh = reader.layout(info)
    rows,truth,valid = exact(Visits(key))
    stop = min(len(j),END)
    returned = max(r['contact'][0] for r in rows)
    d,front = support(B,rows,stop)
    remote = d>=2
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    base = j[:stop].copy()
    drives = np.zeros((len(rows),*base.shape))
    for i,row in enumerate(rows):
        for t,e,gain in pulse(row):
            if base[t,e]!=int(row['sent'])*gain:
                raise ValueError('an unrelated transfer entered the pulse')
            base[t,e] = 0
            drives[i,t,e] = gain
    if np.any(drives.sum(axis=1)):
        raise ValueError('net current')
    means = []
    discrepancy = 0.
    for word in range(1<<len(rows)):
        ledger = base+drives[(word>>np.arange(len(rows))&1).astype(bool)].sum(axis=0)
        if np.array_equal(ledger,j[:stop])!=(word==truth):
            raise ValueError('wrong pulse')
        means.append(predict(mesh,z,ledger))
        if check:
            err = np.max(abs(means[-1]-reach.independent(info,z,ledger)))
            discrepancy = max(discrepancy,float(err))
            if err>=1.e-5:
                raise ValueError('unstable comparison')
    for ledger in [base,j[:stop]]:
        off = predict(mesh,z,ledger,force=False)[:,d>=1]
        if ledger is base:
            quiet = off
        elif not np.array_equal(off,quiet):
            raise ValueError('nonlocal influence with no force')
    means = np.stack(means)
    if np.any(np.ptp(means[:,np.arange(stop)[:,None]<front],axis=0)>1.e-11):
        raise ValueError('early signal')
    actual = means[truth]
    shifted = predict(mesh,z,base+np.roll(j[:stop]-base,1,axis=0))
    raw = tape['rate'][:stop]
    tests = {}
    for label,mask in masks(d,front,returned,stop):
        held = raw[mask]
        x = means[:,mask]
        v = x-x[0]
        scores = reader.S*np.sum(v*(held-x[0]-.5*v),axis=(1,2))
        tests[label] = dict(n=int(mask.sum()),corners=int(mask.any(axis=0).sum()),
                 scores=scores.tolist(),omit=components(x[truth],x[0],held),
                 delay=components(x[truth],shifted[mask],held))
    return dict(launches=[r['launch'] for r in rows],ends=[r['contact'] for r in rows],
                truth=truth,valid=valid,stop=stop,discrepancy=discrepancy,
                remote=np.flatnonzero(remote).tolist(),tests=tests)


def summary(data):
    combined = {}
    for label in next(iter(data.values()))['tests']:
        rows = [case['tests'][label] for case in data.values()]
        scores = []
        for row,case in zip(rows,data.values(),strict=True):
            ll = np.asarray(row['scores'])
            scores.append(ll[case['valid']]-ll[case['truth']])
        ranks = [sum(x) for x in product(*scores)]
        combined[label] = dict(readings=sum(r['n'] for r in rows),
                              rank=sum(int(x>=-1.e-8) for x in ranks),choices=len(ranks),
                              omit=fit([r['omit'] for r in rows]),
                              delay=fit([r['delay'] for r in rows]))
    return combined


def run():
    data = {key:trial(key) for key in KEYS}
    return dict(runs=data,total=summary(data),omit_singleton=summary(
        {key:r for key,r in data.items() if len(r['valid'])>1}))


if __name__=='__main__':
    result = run()
    (HERE/'remote_loops.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for k,x in result['runs'].items():
        print(k,x['discrepancy'],x['tests']['after'])
    for k,x in result['total'].items():
        print(k,x['rank'],x['readings'],[round(x[m]['z'],3) if x[m] else None for m in ('omit','delay')])
