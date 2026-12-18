"""Find four measured signs with every proper nonempty subset isolated on both sides."""
import json

import numpy as np

from ..unison.versions import hashes,THETA
from . import journal_range, clock_fit
from .latency import packet
from .diamonds import order
from .remote_trips import KEYS,HERE


def choices(d,middle,t,width,active,slack=0):
    # All labels are local versions. Keep independent tips, including the option
    # of one home carrying records at two distinct labels.
    choices = [[] for _ in range(28)]
    weights = np.array([1,2,4,8])
    for g in range(*width):
        for direction in [-1,1]:
            w = t+g*direction
            if w<1 or w>len(active):
                continue
            start = 0 if direction<0 else 14
            dist = d.T if direction<0 else d
            words = (dist[middle]<=g).T@weights
            good = (words>0)&(words<15)&active[w-1]
            good &= (np.abs(dist[middle]-g-.5)>slack).all(axis=0)
            if not good.any():
                continue
            for a in np.flatnonzero(good):
                choices[start+words[a]-1].append((int(w),int(a)))
    return choices


def solve(choices,d,limit=2000,slack=0):
    # Each side is an antichain. Every earlier event reaches every later one.
    if not all(choices):
        return None
    budget = [limit]
    def extend(options,used):
        if not options:
            return [used[k] for k in range(28)]
        if budget[0]<=0:
            return None
        budget[0] -= 1
        a = min(options,key=lambda i:len(options[i]))
        for t,i in options[a]:
            left = {}
            for b,rows in options.items():
                if a==b:
                    continue
                if a//14==b//14:
                    keep = [(s,j) for s,j in rows if i!=j and s-t+slack<d[i,j] and t-s+slack<d[j,i]]
                elif a<b:
                    keep = [(s,j) for s,j in rows if s-t>=d[i,j]+slack]
                else:
                    keep = [(s,j) for s,j in rows if t-s>=d[j,i]+slack]
                if not keep:
                    break
                left[b] = keep
            else:
                result = extend(left,dict(used)|{a:(t,i)})
                if result:
                    return result
        return None
    return extend(dict(enumerate(choices)),{})



def chart():
    # Integer units of one third. Each event on a side is placed at the
    # centroid of the vertices indicated by the corresponding nonempty mask.
    anchors = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*3
    masks = np.arange(1,15)
    selections = (masks[:,None]>>np.arange(4))%2
    positions = (selections@anchors)//selections.sum(1)[:,None]
    locations = np.vstack([positions,anchors,positions])
    times = np.repeat([-6,0,6],[14,4,14])
    elapsed = times[None,:]-times[:,None]
    gap = np.sum((locations[:,None]-locations[None,:])**2,axis=2)-elapsed**2
    if (gap[~np.eye(len(gap),dtype=bool)]==0).any():
        raise ValueError('on a null boundary')
    return (gap<0)&(elapsed>0)


def relation(events,d):
    w,h = np.array(events).T
    return w[None,:]-w[:,None]>=d[h[:,None],h[None,:]]


def find(y,d,slack=0,need_signs=True):
    # Retrospective, deterministic search. Only availability enters the selection.
    mid=int(d.max())//2
    rng=np.random.default_rng(1027)
    active=y!=0 if need_signs else np.ones_like(y,bool)
    for j in range(2500):
        t=mid+1+j%7
        m=rng.choice(np.flatnonzero(active[t-1]),4,replace=False)
        if d[m][:,m].max(1).min()<mid-1:
            continue
        opts=choices(d,m,t,(max(1,mid-4),mid+5),active,slack)
        z=solve(opts,d,slack=slack)
        if z:
            events=z[:14]+[(t,int(i)) for i in m]+z[14:]
            if not np.array_equal(relation(events,d),chart()):
                raise ValueError('comparison outside the chart')
            return dict(trial=j+1,events=[(w,h,int(y[w-1,h])) for w,h in events])
    raise ValueError('search exhausted')


def flipped(events,parents,roots,payload):
    # Recommit a single legal reversed hand sign. No trigger, load, parent or
    # other detector reading changes. Compare every ordered pair of records.
    t,h,_ = np.asarray(events).T
    changes = np.zeros((len(t),len(t)),bool)
    for i,(first,site,sign) in enumerate(events):
        state = roots[first-1]
        for w in range(first,t.max()+1):
            layer = payload[w-1].copy()
            if w==first:
                if not sign or int(layer[site,-1])!=sign%256:
                    raise ValueError('missing detector')
                layer[site,-1]=(-sign)%256
            state=hashes(state[parents],layer)
            chosen = t==w
            changes[i,chosen] = (state[h[chosen]]!=roots[w,h[chosen]]).any(axis=1)
    if not np.all(np.diag(changes)):
        raise ValueError('sign has no effect')
    np.fill_diagonal(changes,False)
    if not np.array_equal(changes,chart()):
        raise ValueError('mismatched influence')
    return [''.join(str(int(b)) for b in row) for row in changes]


def run(key):
    y,ds=order(key)
    results = {}
    info,tape,signs,*_ = packet(key)
    book = json.loads((HERE/'manifest.json').read_bytes())
    parents,payload,roots=journal_range.active_chain(info,tape,signs,book[key]['receipts'][0]['active_sha256'])
    data = clock_fit.observations(key,book,stop=min(42,len(y)))
    probabilities = {(int(x['write']),int(x['end'])):float(p) for x,p in
                     zip(data,clock_fit.plus(data,THETA*data['age']),strict=True)}
    for tag in ['parents','contacts','interior','slack']:
        extra=int(tag=='slack')
        sample=find(y,ds['parents' if extra else tag],extra,not extra)
        if tag=='parents':
            group=sample['events']
            ps=[probabilities[w,h] for w,h,_ in group]
            if not all(0<p<1 for p in ps):
                raise ValueError('cannot reverse this sign')
            sample.update(plus_probabilities=ps,effects=flipped(group,parents,roots,payload))
        sites=[(w,h) for w,h,_ in sample['events']]
        sample['different_arrows']={name:int(np.sum(relation(sites,d)!=chart())) for name,d in ds.items()}
        results[tag]=sample
    return results


if __name__=='__main__':
    doc={k:run(k) for k in KEYS}
    (HERE/'dimension.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,v in doc.items():
        print(k, v['parents']['events'][14:18],v['parents']['different_arrows'])
