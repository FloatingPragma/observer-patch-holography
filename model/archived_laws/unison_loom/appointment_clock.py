"""Compare continuous clock readings with what two opposite transfers leave available."""
import json
import numpy as np

from ..chime import sphere
from . import exchange, travel
from .latency import packet
from .travel import HERE, KEYS

TAU = 2*np.pi
NOMINAL = np.pi/6
PAD = 1.e-8
THRESHOLD = np.log(20.)


def select(key):
    raw,_,_,_,hops,d = travel.prep(key)
    mesh = raw.mesh
    cert = json.loads((HERE/'exchange_calibration.json').read_bytes())[key]
    if len(d)!=cert['count'] or cert['error']>PAD/10:
        raise ValueError('unverified calibration')
    slots = np.full((mesh.n,mesh.n),-1,int)
    a,b = mesh.pair.T
    slots[a,b],slots[b,a] = mesh.slot.T
    i,j = d['origin'],d['end']
    mask = (slots[i,j]==0)&(slots[j,i]==2)&(hops[:len(d)]==1)
    if np.any(mask & d['stay']):
        raise ValueError('parked hand moved')
    return d, np.flatnonzero(mask), np.flatnonzero(d['stay'])


def probabilities(d,u,v):
    """Upper and lower probabilities for all phases between u and v."""
    a,c = d['offset'],d['cross']
    first = (c*np.exp(-1j*u)).real
    last = (c*np.exp(-1j*v)).real
    phase = np.angle(c)-u
    hi = np.where((phase%TAU<=v-u+PAD),abs(c),np.maximum(first,last))
    lo = np.where(((phase+np.pi)%TAU<=v-u+PAD),-abs(c),np.minimum(first,last))
    return np.maximum(a+lo-PAD,0.),np.minimum(a+hi+PAD,1.)


def scores(d,l,r,bound):
    """Lower log evidence at each rate cell against a set of independent sign laws."""
    age = d['age']
    Q = travel.cf.plus(d,age*NOMINAL)
    if np.any((Q<=0)|(Q>=1)):
        raise ValueError('inspect endpoints')
    first = age-1+d['stay']
    last = first+np.where(d['stay'],0.,bound)
    # Define the score at the TRUE rate, independently of the grid.
    # The arc endpoints, extrema and projection are Lipschitz in rate.
    x = (l+r)/2
    lo,hi = probabilities(d,x*first,x*last)
    p = np.clip(Q,lo,hi)
    rad = abs(d['cross'])*(r-l)*last/2+2.e-13
    left = np.maximum(p-rad,np.minimum(Q,PAD/2))
    right = np.minimum(p+rad,np.maximum(Q,1-PAD/2))
    value = np.where(d['plus'],np.log(Q/right),np.log((1-Q)/(1-left)))
    # If a flight exceeds the limit, allow any phase in that sign.
    # The expectation is convex in the denominator probability.
    def charge(prob):
        yes,no = Q/prob,(1-Q)/(1-prob)
        broad = d['offset']+np.where(yes>no,1,-1)*(abs(d['cross'])+PAD)
        return broad*yes+(1-broad)*no
    tax = np.maximum(np.log(np.maximum(charge(left),charge(right))),0.)
    return value,np.where(d['stay'],0.,tax)


def envelope(d,bound,*,exceptions=0,step=256,depth=16):
    """Cover one whole turn, subdividing only possible minimizers."""
    idx = np.arange(step)
    saved = dict(lower=np.inf)
    for i in range(depth+1):
        l,r = TAU*idx/step, TAU*(idx+1)/step
        total = np.zeros(len(idx))
        for start in range(0,len(idx),128):
            sl = slice(start,start+128)
            value,tax = scores(d,l[sl,None],r[sl,None],bound)
            total[sl] = value.sum(1)
            if exceptions:
                total[sl] -= np.partition(tax,-exceptions,axis=1)[:,-exceptions:].sum(1)
        j = int(total.argmin())
        def witness(k):
            return dict(lower=float(total[k]),cell=[float(l[k]),float(r[k])])
        if i==depth:
            return min([saved,witness(j)],key=lambda row:row['lower'])
        # Retain the minimum bound on every discarded cell, even if
        # the heuristic used to choose the next cells were inaccurate.
        x = float((l[j]+r[j])/2)
        at,penalty = scores(d,x,x,bound)
        target = float(at.sum()-np.sort(penalty)[::-1][:exceptions].sum())
        keep = total<=max(target,float(total[j]))+.0001
        if not keep.all():
            k = np.where(keep,np.inf,total).argmin()
            if total[k]<saved['lower']:
                saved = witness(k)
        idx = (2*idx[keep,None]+np.arange(2)).ravel()
        step *= 2
    raise AssertionError


def fresh(key,g):
    info = packet(key)[0]
    raw = sphere._codes(info).reshape(320,-1,3).astype(int)
    src,dst,w = g['origin'],g['end'],g['write']-1
    prev = raw[dst,w,1]
    sent = raw[dst,w,2]
    heard = raw[src,w,0]
    if (not np.array_equal(prev//3%3,sent//27) or
            not np.array_equal(heard//9%3,sent//27)):
        raise ValueError('missing input')
    # Reverse the immediately preceding odd split at the last-slot home.
    # No appointment intervenes at either site.
    return (prev//27+prev//9%3)%2==1


def summarize(key,d,ids,park):
    g = d[ids]
    one = g[g['age']==1]
    mask = fresh(key,g)
    points = [travel.RATE,NOMINAL]
    fixed = lambda a:[float(scores(a,x,x,2/3)[0].sum()) for x in points]
    return dict(travel=ids.tolist(),park=park.tolist(),one=len(one),
                plus=int(g['plus'].sum()),one_plus=int(one['plus'].sum()),
                fresh=ids[mask].tolist(),fresh_gains=fixed(g[mask]),
                pairs=len(set(zip(g['origin'],g['end'],strict=True))),
                gains=fixed(g),one_gains=fixed(one),
                exact_shorter=int(exchange.guaranteed(g)[:,1].sum()),
                local_rate=envelope(d[np.r_[ids,park]],2/3))


def collect():
    data = {k:select(k) for k in KEYS}
    cases = {k:summarize(k,*row) for k,row in data.items()}
    d = np.concatenate([g[np.r_[m,n]] for g,m,n in data.values()])
    young = d[d['stay']|(d['age']==1)]
    def profile(group,limits):
        return [dict(limit=b,**envelope(group,b)) for b in limits]
    changed = np.concatenate([g[np.r_[m[fresh(k,g[m])],n]] for k,(g,m,n) in data.items()])
    return dict(cases=cases,fresh=envelope(changed,2/3),one=profile(young,[2/3,.70,.725,.75]),
                pooled=profile(d,[2/3,.75,.80,.82,.83,.85,1.]),
                exceptions=[dict(count=c,**envelope(d,2/3,exceptions=c))
                            for c in [1,2,4,8]])


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
