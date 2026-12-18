"""Can a local actuation already affect a loop which is still blind to the other choice?"""
from itertools import combinations
import json
import numpy as np

from .latency import packet
from .remote_trips import HERE, KEYS, Visits
from .remote_loops import support
from .repeated import choices
from .contact_cone import paths


def changed(book,h):
    """Opposite odd split. Carry the two differences to the next write boundary."""
    t,i = divmod(h,book.M)
    if sum(book.raw[h][:2])%2!=1:
        return {}
    delta = {}
    gain = {}
    while h<(t+1)*book.M:
        k = h%book.M
        a,b = book.pair[k]
        if k==i or a in delta or b in delta:
            u,v,x,y,win = book.raw[h]
            l,r = u+delta.pop(a,0),v+delta.pop(b,0)
            left = (l+r+(win^(k==i)))//2
            right = l+r-left
            if left-l!=x-u:
                gain[book.edge[k]] = left-l-x+u
            if left!=x:
                delta[a] = left-x
            if right!=y:
                delta[b] = right-y
        if not delta:
            break
        h += 1
    if delta and not book.continuing(t,delta):
        return {}
    return gain


def actuators(book,B,stop):
    # Local controls must start on an incident seam. Always include secondary gains.
    ring = np.sign(B).astype(int)
    seen = [[] for _ in ring.T]
    for w in range(2,stop):
        for i,e in enumerate(book.edge):
            h = (w-1)*book.M+i
            u,v,*_ = book.raw[h]
            if (u+v)%2!=1:
                continue
            gains = changed(book,h)
            for g in np.flatnonzero(ring[e]):
                net = int(sum(v*ring[k,g] for k,v in gains.items()))
                if net:
                    seen[g].append((w,i,net))
    return seen


def release(book,seam):
    """Minimum cycle offsets from seam to every slot and opening by local comparisons."""
    chain = paths(book,seam)
    loc = {e:i for i,e in enumerate(book.edge)}
    ages = {h:p[-1] for h,p in chain.items()}
    at,prior = [],[]
    for i,(a,b) in enumerate(book.pair):
        # Either endpoint reached by the slot suffices for the shared appointment.
        at.append(min(ages[x][0]+int(loc[ages[x][1]]>i) for x in [a,b]))
        # Here reach both strictly before their openings.
        prior.append(1+max(ages[x][0] for x in [a,b]))
    return at,prior


def panel(key):
    info,_,_,_,_,_,_,B = packet(key)
    book = Visits(key)
    pairs,w,v = choices(book)
    if v!=list(range(16)):
        raise ValueError('unbalanced words')
    stop = min(b['launch'][0] for _,b in pairs)
    offers = actuators(book,B,stop)
    rows = []
    for a,b in pairs:
        first,seam = a['launch']
        d,_ = support(B,[a],book.T)
        at,prior = release(book,seam)
        cases = []
        for g,dist in enumerate(d.tolist()):
            if dist<2:
                continue
            for t,i,delta in offers[g]:
                if t<=first or t+1>first+dist:
                    continue
                k = t-first-at[i]
                if k>=1:
                    cases.append(dict(corner=g,d=dist,write=t,edge=book.edge[i],delta=delta,
                                k=k,opening=t-first-prior[i]))
        rows.append(dict(source=a['path'][1],seam=seam,first=first,late=b['launch'][0],
                         cases=cases))
    return dict(stop=stop,truth=w,rows=rows)


def counts(panel):
    for label,cut in [('k',1),('k',2),('k',3),('opening',1),('opening',3)]:
        sets = [{c['corner'] for c in r['cases'] if c[label]>=cut} for r in panel['rows']]
        print(label,cut,list(map(len,sets)),len(set.intersection(*sets)),
             max(len(x&y) for x,y in combinations(sets,2)))


if __name__=='__main__':
    data = {k:panel(k) for k in KEYS}
    for k,p in data.items():
        print(k,p['stop'])
        counts(p)
    (HERE/'shutter.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
