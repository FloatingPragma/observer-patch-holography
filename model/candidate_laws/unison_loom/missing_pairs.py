"""Necessary missing comparisons if the moving observer's clock conversion is retained."""
import json
from math import ceil, log, pi

import numpy as np

from . import clock_fit as cf, moving_hand as mh, order_rate, return_clock
from .latency import packet
from .remote_trips import HERE, KEYS, Visits


def budget(score, rewards, costs, threshold=log(20)):
    """Above the threshold even after adversarial omissions, relaxing the last item."""
    if score <= threshold:
        return dict(minimum=0)
    residual = score
    used = 0
    if not np.all(np.asarray(costs)>0) or min(rewards)<-1.e-12:
        raise ValueError('invalid budget')
    for i in np.argsort(-np.asarray(rewards)/costs):
        change,price = float(rewards[i]),int(costs[i])
        if residual-change<=threshold:
            n = ceil((residual-threshold)*price/change)
            # At integer cost n-1 within this item the score still exceeds the threshold.
            return dict(minimum=used+n,log_bound_previous=residual-(n-1)*change/price)
        residual -= change
        used += price
    raise ArithmeticError('even unrestricted phases fail')


def charges(d,dist,extra):
    i,j,b = d['write']-d['age'],d['write'],d['origin']
    lo = np.maximum(1,j-dist[0,b]+1+extra)
    hi = i+dist[b,0]-1-extra
    # Any non-spacelike endpoint implies B_i -> P or P -> B_j.
    # For fixed home and history each possible directed pair is unique:
    # the starts are distinct, the ends are distinct and the directions differ.
    for label in [i,j]:
        if len(set(zip(b,label)))!=len(b):
            raise ValueError('duplicate hand endpoint')
    if np.any(b==0) or np.any(hi<lo):
        raise ValueError('no test at the centre')
    return hi-lo+1


def readings(key,theta):
    info,*_ = packet(key)
    visits = Visits(key)
    d = return_clock.read(key,theta)[0]
    dist = order_rate.delays(info,visits,True)
    selected,_,_ = mh.intervals(d,dist,visits.T,2)
    x = d[selected&(d['age']>=2)]
    return x,charges(x,dist,2),charges(x,dist,0)


def evaluate(samples,theta,mirror):
    d,cost,full = (np.concatenate(c) for c in zip(*samples,strict=True))
    centres = [(n,int(b)) for n,(rows,*_) in enumerate(samples) for b in rows['origin']]
    p = cf.plus(d,d['age']*theta)
    best = np.log(mh.optimum(d,mh.TIGHT,mirror))
    score = float(np.sum(np.log(np.where(d['plus'],p,1-p))-best))-1.e-7
    reward = np.log(mh.optimum(d,2*pi))-best
    by_home = {}
    for h,c in zip(centres,reward,strict=True):
        by_home[h] = by_home.get(h,0.)+float(c)
    def bounds(values,costs):
        return {**budget(score,values,costs),
                'eight_tests':budget(score,values,costs,log(160))['minimum']}

    return dict(n=len(d),score=score,homes=len(by_home),
                interior_options=int(cost.sum()),all_options=int(full.sum()),
                spans=bounds(reward,np.ones(len(d))),
                origins=bounds(list(by_home.values()),np.ones(len(by_home))),
                interior=bounds(reward,cost),whole=bounds(reward,full))


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    panels = {k:readings(k,theta) for k in KEYS}
    return {tag:{'pooled':evaluate(list(panels.values()),theta,mirror),
                 **{k:evaluate([v],theta,mirror) for k,v in panels.items()}}
            for tag,mirror in [('positive',False),('either',True)]}


if __name__=='__main__':
    doc = run()
    (HERE/'missing_pairs.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for tag,p in doc.items():
        for k,r in p.items():
            print(tag,k,*[r[q]['eight_tests'] for q in ['spans','origins','interior','whole']])
