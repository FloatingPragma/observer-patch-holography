"""Signed load transport from receiver reports, with a test valid at the actual stop."""
import argparse
import json
from math import log, log1p
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import betaln

from ..chime import sphere
from ..unison import candidate
from ..unison.round_screen import geometry, receive
from . import counter, read


def evidence(k,n):
    if not 0 <= k <= n:
        raise ValueError('outcome count')
    if n == 0:
        return dict(n=0, successes=0, interval95=[0.,1.])
    def ll(p):
        return k*log(p)+(n-k)*log1p(-p)
    def threshold(p):
        return betaln(k+1,n-k+1)-ll(p)-log(20)
    mid = np.clip(k/n,1.e-12,1-1.e-12)
    lo = brentq(threshold, 1.e-14, mid) if k else 0.
    hi = brentq(threshold, mid, 1-1.e-14) if k<n else 1.
    return dict(n=n, successes=k, proportion=k/n, interval95=[lo,hi],
                fair_minus_55_nats=ll(.5)-ll(.55), fair_minus_45_nats=ll(.5)-ll(.45))


def predict(loads, layers):
    mean = np.asarray(loads,dtype=float).copy()
    loss = 0.
    for _,i,j,_,_ in layers:
        loss += .5*float(np.sum((mean[i]-mean[j])**2))
        mean[i] = mean[j] = (mean[i]+mean[j])/2
    return mean,loss


def trial(folder):
    log,tape,_,receipts = read.receive(folder)
    if (0 in log['final_loads'] and 2 in log['final_loads']) or tape['rate'][:,:,3].any():
        raise ValueError("wrong preparation")
    receive.loads(log, {k:v for k,v in tape.items() if k!='lab'})
    T,n = log['passes'],len(log['faces'])
    if not T:
        return dict(key=folder.name, receipts=receipts, rows=[])
    c = geometry.chart(log['faces'])
    d = counter.replay(c,tape['rate'][:,:,1])
    counts = np.rint(2*counter.capacity(c)*(1-d)).astype(int)
    clock = counts[:,log['faces']].sum(axis=2)
    codes = sphere._codes(log).reshape(n,T,3).astype(int)
    visits,order,_,_,_ = candidate.appointments(log)
    if visits != log['partners']:
        raise ValueError("appointment order")
    layers = sphere._layers(order, visits)
    indices = np.concatenate(layers,axis=1)
    _,i,j,slot,_ = indices
    loads = np.array(log['initial_loads'])-1
    rows = []
    for t in range(T):
        if not np.array_equal(codes[:,t,0]//27-1,loads):
            raise ValueError('opening mismatch')
        mean,loss = predict(loads,layers)
        if abs(loads@loads-mean@mean-loss)>1.e-9:
            raise ValueError('contraction')
        word = codes[i,t,slot]
        a,b,x = word//27-1, word//9%3-1, word//3%3-1
        free = np.abs(a)+np.abs(b)==1
        slower = clock[t,i]-clock[t,j]
        ends = np.where(x!=0,slower,-slower)
        counts = dict(contacts=len(word), ambiguous=int((a*b>0).sum()),
                      opposite=int((a*b<0).sum()), solitary=int(free.sum()),
                      moved=int((free & (x!=a)).sum()),
                      unequal=int((free & (slower!=0)).sum()),
                      slow=int((free & (ends>0)).sum()),
                      negative=int((free & (a+b<0)).sum()),
                      negative_moves=int((free & (a+b<0) & (x!=a)).sum()))
        final = codes[:,t,2]//3%3-1
        if final.sum()!=loads.sum() or (loads@loads-final@final)!=2*counts['opposite']:
            raise ValueError('unbalanced comparison')
        rows.append(dict(**counts, predicted_loss=loss,
                         average_sse=float(np.sum((final-mean)**2)),
                         frozen_sse=int(np.sum((final-loads)**2))))
        loads = final
    return dict(key=folder.name, receipts=receipts, rows=rows)


def report(root):
    trials = [trial(root/f'L{l}-{s}') for l,s in counter.FRESH]
    rows = [r for t in trials for r in t['rows']]
    totals = {k:sum(r[k] for r in rows) for k in rows[0]}
    return dict(trials=trials, totals=totals,
                hand_test=evidence(totals['slow'],totals['unequal']),
                movement_test=evidence(totals['moved'],totals['solitary']))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    print(json.dumps(report(parser.parse_args().root),indent=2,allow_nan=False))
