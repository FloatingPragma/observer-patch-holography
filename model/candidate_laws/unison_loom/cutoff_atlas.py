"""One frozen 3D optical chart. Verify every admitted timing interval in integers."""
import json
from fractions import Fraction
from math import log
from functools import lru_cache

import numpy as np
from scipy.spatial.distance import cdist
from scipy.spatial import ConvexHull

from .cutoff_dimension import directions,archive,wider,HERE,KEYS
from .surface import chart
from .cutoff_paths import receive


UNIT = 100000
RATES = [1000,999,1001]


def calibrate(D,W):
    r,_ = directions(D)
    dist = cdist(r,r)
    keep = D>0
    small = float(((W[keep]-1)/dist[keep]).max())
    high = float((D[keep]/dist[keep]).min())
    scale = round(small+high)/2
    if not small<scale<high:
        raise ValueError('no rounded scale')
    x = np.rint(r*UNIT*scale).astype(np.int64)
    return x,dict(low=small,high=high,scale=scale)


@lru_cache(None)
def budget(q,s,k):
    """Optical ticks from label s through s+k in units of the first interval."""
    r = Fraction(q,1000)
    return Fraction(k) if r==1 else r**(s-1)*(1-r**k)/(1-r)


def certified(norm2,D,W,T,q):
    # For all source labels with enough time left to inspect the bound.
    # At each lag, take the least budget for a required hit or greatest for a miss.
    upper,lower = [],[]
    i,j = np.nonzero(D>0)
    for kind,steps in [('hit',D),('miss',W-1)]:
        for k in sorted(set(steps[i,j].tolist())):
            sel = steps[i,j]==k
            values = norm2[i[sel],j[sel]]
            z = int(values.argmax() if kind=='hit' else values.argmin())
            u,v = int(i[sel][z]),int(j[sel][z])
            s = T-k if (q<1000)==(kind=='hit') else 1
            b = budget(q,s,k)*UNIT
            sq = int(values[z])
            gap = b.numerator**2-sq*b.denominator**2
            if kind=='hit' and gap<0 or kind=='miss' and gap>=0:
                raise ValueError((kind,k,q,u,v))
            row = dict(gap=k,pair=[u,v],label=s,squared=sq,
                       margin=float(abs(float(b)-np.sqrt(sq))/UNIT))
            (upper if kind=='hit' else lower).append(row)
    return dict(hits=upper,misses=lower,least=min(r['margin'] for r in upper+lower))


def timing(norm2,D,W,T,q):
    """Integer first-arrival counts for all ordered pairs and launch labels."""
    i,j = np.nonzero(D>0)
    hist = np.zeros(D.max()+1,dtype=np.int64)
    counts = []
    # Count every first crossing by sorting squared radii within each observed lag.
    for k in range(1,int(D.max())+1):
        d = np.sort(norm2[D==k])
        if not len(d):
            continue
        labels = np.arange(1,T-k+1)
        # For these launches the import actually exists.
        prev = np.zeros(len(labels),int)
        exact = 0
        for lag in range(1,k+1):
            bounds = [(budget(q,int(s),lag)*UNIT)**2 for s in labels]
            limits = [b.numerator//b.denominator for b in bounds]
            n = d.searchsorted(limits,side='right')
            hist[k-lag] += int((n-prev).sum())
            if lag==k:
                exact = int((n-prev).sum())
            prev = n
        if np.any(prev!=len(d)):
            raise ValueError('predicted too late')
        counts.append([k,int(len(d)),exact])
    pairs = len(i)
    n = int(np.sum(T-D[i,j]))
    if (hist.sum()!=n or int(hist[1:].sum())!=n-int(hist[0]) or np.any(W[i,j]>D[i,j])):
        raise ValueError('incomplete counts')
    return dict(ordered=pairs,comparisons=n,exact=int(hist[0]),early=int(hist[1:].sum()),
                stopped=pairs*T-n,advance=hist.tolist(),by_lag=counts)


def alternatives(X,D,W):
    # A global change of scale can work iff the lower endpoint is below the upper.
    i,j = np.nonzero(D>0)
    h = np.maximum(X[i,j],1.e-12)
    lo,hi = float(((W[i,j]-1)/h).max()),float((D[i,j]/h).min())
    return dict(lower=lo,upper=hi,at_unit=int(np.count_nonzero((h<=D[i,j])&(h>W[i,j]-1))))


def run():
    doc = dict(unit=UNIT,histories={})
    for key in KEYS:
        y,D,_ = archive(key)
        W,T = wider(key),len(y)
        if key==KEYS[0]:
            x,doc['calibration'] = calibrate(D,W)
            doc['sites'] = x.tolist()
            doc['hull'] = sorted(ConvexHull(x).vertices.tolist())
            norm2 = np.sum((x[:,None]-x)**2,axis=-1)
            # Independent spherical chart only for the comparisons.
            info = receive(HERE/'records'/key)[0]
            xyz = chart(info['faces']).xyz[np.array(info['faces'])].mean(axis=1)
            xyz /= np.linalg.norm(xyz,axis=1,keepdims=True)
            rivals = dict(chord=cdist(xyz,xyz),surface=np.arccos(np.clip(xyz@xyz.T,-1.,1.)),
                          plane=cdist(x[:,:2],x[:,:2])/UNIT,
                          shuffled=cdist(np.roll(x,160,axis=0),np.roll(x,160,axis=0))/UNIT,
                          main=np.sqrt(norm2)/UNIT)
        records = {}
        for q in RATES:
            proof = certified(norm2,D,W,T,q)
            stats = timing(norm2,D,W,T,q)
            records[str(q)] = dict(proof=proof,stats=stats,log_growth=-log(q/1000))
            print(key,q,stats['comparisons'],stats['exact'],stats['early'],round(proof['least'],5),flush=True)
        doc['histories'][key] = dict(stop=T,records=records,
                    alternatives={k:alternatives(x0,D,W) for k,x0 in rivals.items()})
    return doc


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_atlas.json').write_text(json.dumps(doc,separators=(',',':'),allow_nan=False)
                                            .replace('},{','},\n{')+'\n')
    print(doc['calibration'],len(doc['hull']),0 in doc['hull'])
    print(doc['histories'][KEYS[0]]['alternatives'])
