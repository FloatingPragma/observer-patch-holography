"""Check the unwritten choices and the received loop readings on three-corner panels."""
import json
from collections import Counter
import numpy as np
from scipy.special import logsumexp

from . import polarity as p, polarity_region as region
from .law import BOOKINGS,HERE


def prior(d):
    # Zero the entire launch. No hidden transfer or report can set the baseline.
    source,_ = p.product_replay.record(d.key,3)
    source.gain = source.gain.copy()
    source.gain[1:] = 0.
    return p.product_replay.predict(source,0.)[2][2,:,2:]


def compare(n,w,actual,base,y):
    # Changes of central phase by n/6, one component per loop.
    w = w/w.sum()
    match = np.all(n==actual,axis=1)
    a = np.log(w[match].sum())
    b = sum(np.log(w[row==x].sum()) for row,x in zip(n.T,actual,strict=True))
    mu = np.exp(-1j*n/6)*(base[:,0]+1j*base[:,1])
    score = -abs(y-mu)**2/6
    joint = logsumexp(np.log(w)+score.sum(1))
    marginal = logsumexp(np.log(w[:,None])+score,axis=0).sum()
    truth = score[match][0].sum()
    null = -np.sum(abs(y)**2)/6
    # Upper bound by data processing on any advantage over independent
    # circulations, in expectation for this conditional experiment.
    entropy = lambda v: -float(np.sum(v*np.log(v)))
    def marginal_entropy(z):
        _,idx = np.unique(z,return_inverse=True,axis=0)
        return entropy(np.bincount(idx.ravel(),weights=w))
    total = sum(marginal_entropy(col) for col in n.T)-marginal_entropy(n)
    return dict(circulation=a-b,potential=total,loop=joint-marginal,
                over_blank=joint-null,revealed=truth-joint)


def run():
    out = {}
    for l,s in BOOKINGS:
        k = f'L{l}-{s}'
        R = region.Region(k)
        d = R.d
        mean = prior(d)
        _,_,_,j,o,c,z,B = p.packet(k)
        W = np.zeros(len(d.C))
        estimate = (o[2]+c[1]-o[1]-c[0])/2+B@z[1]/3
        rows = []
        for h,f in enumerate(R.faces):
            if not R.admission(h):
                continue
            _,edges,law = R.count(h)
            v = np.array(list(law),int)
            w = np.array(list(law.values()),float)
            p0 = w/w.sum()
            n = v@d.C[edges][:,f]
            actual = j[1,edges]
            score = compare(n,w,actual@d.C[edges][:,f],mean[f],d.doublet[2,f])
            m = p0@v
            a = actual-m
            W[edges] += a/12
            score.update(conditional=float(p0@np.sum((v-m)**2,axis=1)/12),
                         realized=float(a@a/12),electric=float(a@(estimate[edges]-m)/12))
            rows.append(score)
        totals = {q:sum(r[q] for r in rows) for q in rows[0]}
        # The same seam can enter more than one local score. Combine weights
        # before applying the noise covariance.
        variance = 3*(W@W)+(39/25)/9*np.sum((W@B)**2)
        totals.update(homes=len(rows),variance=variance)
        out[k] = totals
    for level in ['L1','L2']:
        sample = [u for k,u in out.items() if k.startswith(level)]
        out[level] = {name:sum(v[name] for v in sample) for name in sample[0]}
    return out


if __name__=='__main__':
    doc = run()
    print(doc['L2'])
    (HERE/'polarity_forecast.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
