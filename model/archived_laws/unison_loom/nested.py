"""Score repeated hidden choices, expanding the admissible detector set as bits are revealed."""
from itertools import permutations
from math import exp,log
import json

import numpy as np
from scipy.special import logsumexp

from . import reader
from .field_tag import predict
from .latency import packet
from .remote_trips import HERE, KEYS
from .repeated import END


def forecast(key,panel,independent=False,end=END):
    info,tape,_,j,*_ = packet(key)
    start = max(t['late'] for t in panel['rows'])+1
    mesh = reader.layout(info)
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    base = j[:end].copy()
    for i,t in enumerate(panel['rows']):
        if panel['truth']>>i&1:
            base[t['late']-1:t['late']+1,t['seam']] -= [1,-1]
    means = []
    for word in range(16):
        flux = base.copy()
        for i,t in enumerate(panel['rows']):
            if word>>i&1:
                flux[t['late']-1:t['late']+1,t['seam']] += [1,-1]
        if np.array_equal(flux,j[:end])!=(word==panel['truth']):
            raise ValueError('wrong label')
        if independent:
            from .reach import independent as alternate
            result = alternate(info,z,flux)
        else:
            result = predict(mesh,z,flux)
        means.append(result[start:])
    return np.stack(means),tape['rate'][start:end]


def masks(panel,n):
    for k in (1,3):
        for test in ['k','opening']:
            bits = np.zeros(n,int)
            for i,row in enumerate(panel['rows']):
                for case in row['cases']:
                    if case[test]>=k:
                        bits[case['corner']] |= 1<<i
            yield test+str(k),bits


def score(pred,raw,field,word,fixed=None):
    # Keep only scalar summaries of the reports and of the pair separations.
    ll = -np.sum((pred-raw)**2,axis=(1,3))*reader.S/2
    energy = [reader.S*np.sum((pred-pred[np.arange(16)^(1<<i)])**2,axis=(1,3))
              for i in range(4)]
    steps = {}
    for left in range(1,16):
        use = (field&left)==left
        v = ll[:,use].sum(axis=1)
        possible = ((np.arange(16)^word)&(15^left))==0
        for i,e in enumerate(energy):
            if (left>>i)&1:
                separation = e[:,use].sum(axis=1)
                utility = float(np.mean(log(2)-np.logaddexp(0,-separation/8)))
                same = ((np.arange(16)^word)&(1<<i))==0
                gain = float(log(2)+logsumexp(v[possible&same])-logsumexp(v[possible]))
                steps[left,i] = dict(bit=i,corners=int(use.sum()),utility=utility,gain=gain)
    trials = []
    for order in permutations(range(4)):
        left = 15
        rows = []
        for i in order:
            rows.append(steps[left,i])
            left ^= 1<<i
        trials.append(dict(steps=rows,utility=round(sum(x['utility'] for x in rows),7),
                           log_e=sum(x['gain'] for x in rows)))
    best = max(trials,key=lambda z:z['utility'])
    if fixed is not None:
        best = trials[list(permutations(range(4))).index(fixed)]
    return dict(best,average=float(logsumexp([x['log_e'] for x in trials])-log(24)),
                all_corners=np.flatnonzero(field==15).tolist())


def run(independent=False):
    data = json.loads((HERE/'shutter.json').read_bytes())
    out = {}
    for key,case in data.items():
        pred,raw = forecast(key,case,independent)
        out[key] = {label:score(pred,raw,m,case['truth']) for label,m in masks(case,raw.shape[1])}
    return dict(runs=out,total=summarize(out,out[KEYS[0]].keys()))


def summarize(out,labels):
    totals = {}
    for label in labels:
        totals[label] = {}
        for attr in ['log_e','average']:
            log_e = sum(row[label][attr] for row in out.values())
            totals[label][attr] = dict(value=log_e,tail=exp(-max(0.,log_e)))
    return totals


if __name__=='__main__':
    doc = run()
    (HERE/'nested.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for label,row in doc['total'].items():
        print(label,row)
